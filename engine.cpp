#include "core.h"
#include "tables.h"
#include <opxy/math/Q31.hpp>

namespace reaction {
using opxy::i16;
using opxy::i32;
using opxy::u16;
using opxy::u32;
using opxy::q31::multiply;

// Highest set bit; Blackfin links no libgcc, so no __builtin_clz.
inline u32 top_bit(u32 v) {
    u32 b = 0;
    if (v >> 16) { v >>= 16; b += 16; }
    if (v >> 8) { v >>= 8; b += 8; }
    if (v >> 4) { v >>= 4; b += 4; }
    if (v >> 2) { v >>= 2; b += 2; }
    if (v >> 1) b += 1;
    return b;
}

// inc × ratio / 2^28 from 16-bit halves (no 64-bit arithmetic), held below Nyquist.
inline u32 mul_u32_q28(u32 inc, u32 ratio) {
    const u32 ih = inc >> 16, il = inc & 0xffffu, rh = ratio >> 16, rl = ratio & 0xffffu;
    const u32 hi = ih * rh;
    if (hi >= (1u << 27)) return 0x7fffffffu;
    const u32 mid = ((ih * rl) >> 4) + ((il * rh) >> 4) + ((il * rl) >> 20);
    const u32 out = (hi << 4) + ((mid + 128) >> 8);
    return out > 0x7fffffffu ? 0x7fffffffu : out;
}

// log2(v) in Q16 octaves, v > 0.
inline i32 log2_q16(u32 v) {
    const u32 b = top_bit(v);
    const u32 x = v << (31 - b);
    const u32 i = (x >> 26) & 31u;
    const i32 f = static_cast<i32>((x >> 11) & 0x7fffu);
    return static_cast<i32>(b << 16) + log2_table[i] + (((log2_table[i + 1] - log2_table[i]) * f) >> 15);
}

// 1 + cents·ln2/1200 in Q28 from Q8 cents; first order, 0.07 cent error at 16 cents.
inline u32 cents_ratio_q28(i32 cents_q8) {
    return static_cast<u32>((1 << 28) + ((cents_q8 * 155054) >> 8));
}

// Reciprocal for polyBLEP: ((p >> 8) * r) >> 16 = p / inc in Q15.
inline u32 blep_reciprocal(u32 inc) { return inc >> 8 ? 0x7fffffffu / (inc >> 8) : 0; }

// Rising saw in Q15 with a polyBLEP step correction (as the reference render).
inline i32 saw(u32 p, u32 inc, u32 r) {
    i32 s = static_cast<i32>(p >> 16) - 32768;
    if (p < inc) {
        const i32 one = 32768 - static_cast<i32>(((p >> 8) * r) >> 16);
        s += (one * one) >> 15;
    } else if (0u - p < inc) {
        const i32 one = 32768 - static_cast<i32>((((0u - p) >> 8) * r) >> 16);
        s -= (one * one) >> 15;
    }
    return s;
}

// The plain ramp, saw() without its polyBLEP step.
inline i32 ramp(u32 p) { return static_cast<i32>(p >> 16) - 32768; }

// sin(2π·p) for a 32-bit phase, Q15, from arithmetic alone: the parabola 4u(1 − |u|), then
// + 0.225·(y|y| − y), which takes its 3rd harmonic from −30 to about −55 dB. No table: a table in the
// module's DDR missed the cache on almost every read (Organ cost ~2.2% of the block on the device).
inline i32 osc_sine(u32 p) {
    const i32 x = static_cast<i32>(p) >> 16;
    const i32 a = x < 0 ? -x : x;
    const i32 y = (x * (32768 - a)) >> 13;
    const i32 ya = y < 0 ? -y : y;
    return y + (((((y * ya) >> 15) - y) * 7373) >> 15);
}

// Where saw() differs from ramp(): the samples of a block whose phase is within one increment after a
// wrap (p < inc) or before one (−p < inc). Calls fix(i) for each, in order, stepping from one to the
// next with a divide instead of testing every sample.
template <class Fix>
inline void wraps(u32 p, u32 inc, Fix fix) {
    if (!inc) return;
    for (u32 i = 0; i < opxy::block_frames;) {
        if (p < inc || 0u - p < inc) fix(i);
        const u32 d = 0u - p;  // distance to the next wrap; 0 at p = 0
        if (d > inc && ((d - 1) >> 6) >= inc) return;  // (d − 1) / inc >= 64: no more wraps this block
        // k = (d − 1) / inc, now under 64: six shift-and-subtract steps, exact, no library divide.
        u32 k = 1;
        if (d > inc) {
            u32 r = d - 1;
            k = 0;
            for (int b = 5; b >= 0; --b)
                if ((r >> b) >= inc) { r -= inc << b; k |= 1u << b; }
        }  // lands where −p is in [1, inc]: the pre-wrap sample or the one before p = 0
        i += k;
        p += k * inc;
    }
}

// The two per-sample passes as their own functions: inlined into render()'s tone loop, GCC kept them as
// branch loops (about 4 cycles of taken-branch a sample); alone they become zero-overhead hardware loops.
__attribute__((noinline)) void saw_pass(i32* mix, u32 pa, u32 off, u32 ia, i32 gain) {
    for (unsigned i = 0; i < opxy::block_frames; ++i) {
        mix[i] += ((ramp(pa) + ramp(pa + off)) * gain) >> 15;
        pa += ia;
    }
}
__attribute__((noinline)) void sine_pass(i32* mix, u32 p, u32 inc, i32 gain) {
    for (unsigned i = 0; i < opxy::block_frames; ++i) {
        mix[i] += (osc_sine(p) * gain) >> 15;
        p += inc;
    }
}

// The canopy and the output stage over a block: SVF low-pass, ×3 make-up, cubic soft clip (unity for small
// signals, peak exactly 0.25 FS, outputPeakQ31). Its own function so it is a hardware loop; the integrators
// live in registers (written through the voice they would be reloaded every sample).
__attribute__((noinline)) void filter_pass(const i32* mix, i32* output, i32& state1, i32& state2, i32 a1, i32 a2, i32 a3) {
    i32 ic1 = state1, ic2 = state2;
    for (unsigned i = 0; i < opxy::block_frames; ++i) {
        const i32 x = (mix[i] * 18919) >> 3;  // level 1/√3: as loud as the old three-tone chord; 1.0 = 2^27
        const i32 v3 = x - ic2;
        const i32 v1 = multiply(a1, ic1) + multiply(a2, v3);
        const i32 v2 = ic2 + multiply(a2, ic1) + multiply(a3, v3);
        ic1 = 2 * v1 - ic1;
        ic2 = 2 * v2 - ic2;
        const i32 c = 6 * v2 > 0x2fffffff ? 0x2fffffff : 6 * v2 < -0x2fffffff ? -0x2fffffff : 6 * v2;
        const i32 u = c * 2 + multiply(c, 0x55555555);
        output[i] = multiply(u - multiply(multiply(u, u), multiply(u, 0x2aaaaaab)), 0x30000000);
    }
    state1 = ic1;
    state2 = ic2;
}

inline u16 step(u16 s) { return static_cast<u16>((s >> 1) ^ (-(s & 1u) & 0xb400u)); }

inline i32 clamp(i32 x, i32 limit) { return x > limit ? limit : x < -limit ? -limit : x; }

// The root sine against the saw pair: 0.84 · √3/3 (as loud as the old per-tone octave sines on a chord).
const i32 kRootLevel = 15892;

// Callbacks run serially per voice; owner is a stable nonzero voice ID.
inline void start(Voice& v, Shared&, u32 owner) {
    v.phase = 0x10000000u;
    v.offset = 0x9e3779b9u;
    v.ic1 = v.ic2 = 0;
    v.benv = opxy::q31::maximum;
    for (unsigned c = 0; c < living_cells; ++c) { v.cell_u[c] = 32767; v.cell_v[c] = 0; }  // a bare canopy at the strike
    v.living = 0;
    v.cell_tick = 0;
    if (!v.lfsr) v.lfsr = static_cast<u16>((0xace1u ^ owner) | 1u);
}

// The living filter (Feed): a 16-cell Gray-Scott ring (F .035, k .062, Du .2, Dv .1), stepped every
// fourth block. Spots seeded at random (up to about one a second at full Feed) grow, wander, split and
// die; their activity in the first eight cells, glided, opens gaps in the canopy.
inline void grow(Voice& v, i32 feed) {
    if (++v.cell_tick & 3) return;
    v.lfsr = step(v.lfsr);
    if (v.lfsr < static_cast<u16>((381 * (feed >> 16)) >> 15)) {  // 65536 / 172 steps a second
        v.lfsr = step(v.lfsr);
        const u32 c = v.lfsr & (living_cells - 1), d = (c + 1) & (living_cells - 1);
        v.cell_v[c] = v.cell_v[d] = 26214;
        if (v.cell_u[c] > 13107) v.cell_u[c] = 13107;
        if (v.cell_u[d] > 13107) v.cell_u[d] = 13107;
    }
    // One Euler step in place around the ring, keeping each cell's old value for its neighbour.
    const i32 F = 1147, Fk = 1147 + 2032, Du = 6554, Dv = 3277;
    const i32 first_u = v.cell_u[0], first_v = v.cell_v[0];
    i32 left_u = v.cell_u[living_cells - 1], left_v = v.cell_v[living_cells - 1];
    for (u32 c = 0; c < living_cells; ++c) {
        const i32 cu = v.cell_u[c], cv = v.cell_v[c];
        const i32 ru = c + 1 < living_cells ? v.cell_u[c + 1] : first_u;
        const i32 rv = c + 1 < living_cells ? v.cell_v[c + 1] : first_v;
        const i32 uvv = (((cu * cv) >> 15) * cv) >> 15;
        const i32 nu = cu + ((Du * (left_u + ru - 2 * cu)) >> 15) - uvv + ((F * (32768 - cu)) >> 15);
        const i32 nv = cv + ((Dv * (left_v + rv - 2 * cv)) >> 15) + uvv - ((Fk * cv) >> 15);
        v.cell_u[c] = static_cast<i16>(nu < 0 ? 0 : nu > 32767 ? 32767 : nu);
        v.cell_v[c] = static_cast<i16>(nv < 0 ? 0 : nv > 32767 ? 32767 : nv);
        left_u = cu;
        left_v = cv;
    }
    i32 sum = 0;
    for (u32 c = 0; c < 8; ++c) sum += v.cell_v[c];
    const i32 active = (sum >> 3) * 3;
    v.living += ((active > 32767 ? 32767 : active) - v.living) >> 3;
}

inline void initialize(Voice& v, Shared& shared, u32 owner) {
    v.walk = 0;
    v.primed = 0;
    v.lfsr = 0;
    v.root_phase = 0;
    start(v, shared, owner);
}

inline void destroy(Voice&, Shared&, u32) {}

inline void render(Voice& v, Shared&, u32, opxy::Output output, opxy::Parameters parameters,
                   opxy::Pitch pitch) {
    for (unsigned k = 0; k < smoothed_count; ++k) {
        const i32 t = parameters[k] < 0 ? 0 : parameters[k];
        v.smooth[k] = v.primed ? v.smooth[k] + ((t - v.smooth[k]) >> 2) : t;
    }
    v.primed = 1;

    // Diffuse: the pair's detune spread plus a slow wander.
    v.lfsr = step(v.lfsr);
    v.walk += multiply(static_cast<i32>(static_cast<i16>(v.lfsr)) * 32768 - v.walk, walk_coef);
    const i32 diffuse = v.smooth[s_diffuse];
    const i32 wander = clamp(v.walk, (1 << 26) - 1) * 32;
    const i32 spread_q8 = 512 + multiply(diffuse, 13 * 256);
    const i32 wobble_q8 = multiply(multiply(wander, diffuse), 358);  // ±1.4 cents
    const u32 root = pitch[0];
    const u32 ia = mul_u32_q28(root, cents_ratio_q28(wobble_q8 - spread_q8));
    // The second saw is the first one, offset: the offset grows by the detune's whole block of phase
    // each block, so the pair beats as a detuned pair from one accumulator.
    v.offset += (mul_u32_q28(root, cents_ratio_q28(wobble_q8 + spread_q8)) - ia) * opxy::block_frames;

    // Root: saw pair × (1 − 0.6·root); a sine an octave below × root·(1.4 − 0.6·root): silent (and
    // skipped) at 0, 0.26 at the default 0.2, 0.8 at full.
    const i32 rt = v.smooth[s_root];
    const i32 saw_gain = (opxy::q31::maximum - multiply(rt, 0x4ccccccd)) >> 17;
    const i32 root_gain = ((multiply(rt, 0x5999999a - multiply(rt, 0x26666666)) >> 15) * kRootLevel) >> 15;

    // The saw pair: plain ramps, branch-free; then the few samples around each wrap get their polyBLEP
    // (the mix only adds, so replacing a sample's plain sum with saw()'s is exact).
    i32* const mix = v.mix;
    for (unsigned i = 0; i < opxy::block_frames; ++i) mix[i] = 0;
    const u32 pa0 = v.phase, pb0 = pa0 + v.offset, ra = blep_reciprocal(ia);
    saw_pass(mix, pa0, v.offset, ia, saw_gain);
    v.phase = pa0 + ia * opxy::block_frames;
    const auto fix = [&](u32 i) {
        const u32 a = pa0 + i * ia, b = pb0 + i * ia;
        mix[i] += (((saw(a, ia, ra) + saw(b, ia, ra)) * saw_gain) >> 15) - (((ramp(a) + ramp(b)) * saw_gain) >> 15);
    };
    wraps(pa0, ia, fix);
    wraps(pb0, ia, [&](u32 i) {
        const u32 a = pa0 + i * ia;
        if (!(a < ia || 0u - a < ia)) fix(i);  // saw a's own pass already fixed it
    });
    if (root_gain) {
        const u32 io = root >> 1;  // one octave below the played note, undetuned
        sine_pass(mix, v.root_phase, io, root_gain);
        v.root_phase += io * opxy::block_frames;
    }

    // Canopy: the cutoff, in Q16 octaves: canopy × (1 + 6.5·bite·env) × 50% key tracking, plus up to
    // one octave where the living ring's spots open gaps (Feed).
    grow(v, v.smooth[s_feed]);
    const i32 bite_amount = multiply(bite_q31, v.benv);
    i32 octaves = log2_200_q16 + multiply(v.smooth[s_canopy], log2_40_q16)
                + log2_q16(65536u + static_cast<u32>(multiply(bite_amount, 425984))) - (16 << 16)
                + ((log2_q16(root ? root : 1u) + log2_fs_minus_32_q16 - log2_middle_c_q16) >> 1)
                + ((((v.smooth[s_feed] >> 16) * v.living) >> 15) << 1);
    octaves = octaves < svf_l0_q16 ? svf_l0_q16 : octaves >= svf_l1_q16 ? svf_l1_q16 - 1 : octaves;
    const u32 at = static_cast<u32>(octaves - svf_l0_q16);
    const i32* c = svf_q31 + (at >> 11) * 3;
    const i32 frac = static_cast<i32>((at & 0x7ffu) << 20);
    const i32 a1 = c[0] + multiply(c[3] - c[0], frac);
    const i32 a2 = c[1] + multiply(c[4] - c[1], frac);
    const i32 a3 = c[2] + multiply(c[5] - c[2], frac);
    v.benv = multiply(v.benv, bite_decay);

    filter_pass(mix, output, v.ic1, v.ic2, a1, a2, a3);
}
}
