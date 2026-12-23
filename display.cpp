#include "display.h"
#include "core.h"  // bite_q31, shared with the voice

// Reaction's screen: one halftone of a Gray-Scott colony under the stock header. Each stab seeds a
// spot and three satellites around the field's centre; Root adds an inner ring; Canopy sets the
// pattern's scale; Diffuse makes the seeds wander; Feed spawns new spots while held, as the voice's
// living filter. Sixteen dot sizes and bilinear sampling, as the concept page. The field grows while
// notes sound (and 1.5 s after), dissolves back to the seed spots, then freezes; at most 16 dots
// redraw a frame.
namespace reaction {
namespace screen {
using opxy::i32;
using opxy::u32;
using opxy::draw::unit;

const u32 redraw_budget = 16;
// The colony's growth kill rate (Q15) and where the release ramp ends; every stab also speckles.
const i32 kFeed = 1147, kGrow = 1966, kDissolve = 2424;  // F .035, k .060 (labyrinths), ramping to .074
const i32 kSpeckle = 6;
const i32 kGain = 32;  // field concentration to stroke, x2 (Q4): spot cores full, the channels between dark
const i32 pitch_q10 = 19661;                 // 480 / 25 px, Q10
const i32 left_q10 = 9830, top_q10 = 50381;  // 9 rows centred in y 38..214
// Line engraving (screen revision 04, h5): each dot is a 14 px, 45-degree stroke scaled 0.3 + 1.65c
// (up to 27 px, the diagonal pitch, so dense colony joins into unbroken lines), greys 6..10.
const i32 level_scale[16] = {unit, 508, 610, 712, 815, 917, 1020, 1122, 1225, 1327, 1429, 1532, 1634, 1737, 1840, 1942};
const u32 level_shade[16] = {0, 6, 7, 7, 7, 7, 8, 8, 8, 8, 9, 9, 9, 9, 10, 10};
inline i32 amount15(i32 q31) { return q31 < 0 ? 0 : q31 >> 16; }
inline opxy::u16 step(opxy::u16 s) { return static_cast<opxy::u16>((s >> 1) ^ (-(s & 1u) & 0xb400u)); }
inline i32 clip15(i32 x) { return x < 0 ? 0 : x > 32767 ? 32767 : x; }

// Simulation size for a scale in quarters (6..12): 25z x 9z cells.
inline void resize(DisplayState& s, u32 zq) {
    const u32 nx = (25 * zq + 2) >> 2, ny = (9 * zq + 2) >> 2;
    if (s.nx) {  // nearest-cell resample: bilinear blurs the spots until they die
        opxy::i16* du = s.u[s.side ^ 1];
        opxy::i16* dv = s.v[s.side ^ 1];
        for (u32 y = 0; y < ny; ++y)
            for (u32 x = 0; x < nx; ++x) {
                const u32 from = (y * s.ny / ny) * s.nx + x * s.nx / nx;
                du[y * nx + x] = s.u[s.side][from];
                dv[y * nx + x] = s.v[s.side][from];
            }
        s.side ^= 1;
    } else {
        for (u32 c = 0; c < nx * ny; ++c) { s.u[s.side][c] = 32767; s.v[s.side][c] = 0; }
    }
    s.nx = nx; s.ny = ny; s.zq = zq;
    // Dot centres in Q8 cells, (i + 0.5)·nx/36 - 0.5, clamped to the field.
    for (u32 i = 0; i < dots_x; ++i) {
        const i32 c = static_cast<i32>((2 * i + 1) * nx * 128 / dots_x) - 128;
        s.col_q8[i] = static_cast<opxy::u16>(c < 0 ? 0 : c > static_cast<i32>((nx - 1) << 8) ? (nx - 1) << 8 : c);
    }
    for (u32 j = 0; j < dots_y; ++j) {
        const i32 c = static_cast<i32>((2 * j + 1) * ny * 128 / dots_y) - 128;
        s.row_q8[j] = static_cast<opxy::u16>(c < 0 ? 0 : c > static_cast<i32>((ny - 1) << 8) ? (ny - 1) << 8 : c);
    }
    s.settled = 0;
}

// Adds `amount` (Q15, may be negative) in a disc at a dot position (Q8 dots), radius Q8 dots.
inline void seed(DisplayState& s, i32 dx, i32 dy, i32 radius, i32 amount) {
    const i32 z = static_cast<i32>(s.zq);  // cells per dot, in quarters
    const i32 cx = (dx * z) >> 2, cy = (dy * z) >> 2, r = (radius * z) >> 2;  // Q8 cells
    const i32 r2 = r > 205 ? r : 205;  // at least 0.8 cell
    opxy::i16* u = s.u[s.side];
    opxy::i16* v = s.v[s.side];
    for (i32 y = (cy - r2) >> 8; y <= (cy + r2) >> 8; ++y) {
        if (y < 0 || y >= static_cast<i32>(s.ny)) continue;
        for (i32 x = (cx - r2) >> 8; x <= (cx + r2) >> 8; ++x) {
            if (x < 0 || x >= static_cast<i32>(s.nx)) continue;
            const i32 ox = (x << 8) + 128 - cx, oy = (y << 8) + 128 - cy;
            if ((ox >> 4) * (ox >> 4) + (oy >> 4) * (oy >> 4) > (r2 >> 4) * (r2 >> 4)) continue;
            const u32 c = static_cast<u32>(y) * s.nx + static_cast<u32>(x);
            v[c] = static_cast<opxy::i16>(clip15(v[c] + amount));
            if (amount > 0) u[c] = static_cast<opxy::i16>(clip15(u[c] - (amount >> 1)));
        }
    }
    s.settled = 0;
}

// One Gray-Scott step, Du .2 / Dv .1, Neumann edges. F about .035 (Diffuse jitters it, as the
// concept) holds spots at ~20-35% of the field (.04 carpeted it); k .062 grows, higher dissolves.
inline void grow(DisplayState& s, i32 F, i32 k) {
    const i32 Fk = F + k, Du = 6554, Dv = 3277;
    const i32 nx = static_cast<i32>(s.nx), ny = static_cast<i32>(s.ny);
    const opxy::i16* u = s.u[s.side];
    const opxy::i16* v = s.v[s.side];
    opxy::i16* nu = s.u[s.side ^ 1];
    opxy::i16* nv = s.v[s.side ^ 1];
    for (i32 y = 0; y < ny; ++y) {
        const i32 up = y ? -nx : 0, down = y < ny - 1 ? nx : 0;
        for (i32 x = 0; x < nx; ++x) {
            const i32 c = y * nx + x, l = x ? -1 : 0, r = x < nx - 1 ? 1 : 0;
            const i32 cu = u[c], cv = v[c];
            const i32 uvv = (((cu * cv) >> 15) * cv) >> 15;
            const i32 lu = u[c + l] + u[c + r] + u[c + up] + u[c + down] - 4 * cu;
            const i32 lv = v[c + l] + v[c + r] + v[c + up] + v[c + down] - 4 * cv;
            nu[c] = static_cast<opxy::i16>(clip15(cu + ((Du * lu) >> 15) - uvv + ((F * (32768 - cu)) >> 15)));
            nv[c] = static_cast<opxy::i16>(clip15(cv + ((Dv * lv) >> 15) + uvv - ((Fk * cv) >> 15)));
        }
    }
    s.side ^= 1;
    s.settled = 0;
}

// A seed's position, Q8 dots: `step` thirds of a turn around the field's centre (0 at the top),
// `radius` Q8 dots, stretched to the field's width.
inline void place(const DisplayState& s, i32 step, i32 radius, i32& x, i32& y) {
    const i32 tenths = 2700 + step * 1200 >= 3600 ? 2700 + step * 1200 - 3600 : 2700 + step * 1200;
    const i32 cosine_at = tenths + 900 >= 3600 ? tenths - 2700 : tenths + 900;
    x = 3200 + ((opxy::draw::sine(cosine_at) * radius * 2) >> 10) + s.wander_x;  // centre 12.5, 4.5 dots
    y = 1152 + ((opxy::draw::sine(tenths) * radius * 7) >> 13) + s.wander_y;
}

// The strike's seeds: the note at the centre, three satellites around it (more blobs to meet and join
// into mazes), Root's inner ring, and a speckle that Feed thickens.
inline void strike(DisplayState& s, const opxy::SynthScreenInput& in, i32 strength) {
    const i32 root = amount15(in.slots()[2]), feed = amount15(in.slots()[3]);
    seed(s, 3200 + s.wander_x, 1152 + s.wander_y, 384, strength);
    for (i32 k = 0; k < 3; ++k) {
        i32 x, y;
        place(s, k, 640, x, y);
        seed(s, x, y, 256, strength);
        seed(s, x + ((x - 3200) >> 2) + 96, y + ((y - 1152) >> 2) - 64, 154, strength >> 1);
        if (root > 1638) {
            place(s, k, 320, x, y);
            seed(s, x, y, 154, (root * 4) / 5);
        }
    }
    for (i32 k = 0; k < kSpeckle + ((feed * 40) >> 15); ++k) {
        s.lfsr = step(s.lfsr);
        const i32 x = static_cast<i32>((static_cast<u32>(s.lfsr) * (dots_x * 256)) >> 16);
        s.lfsr = step(s.lfsr);
        seed(s, x, static_cast<i32>((static_cast<u32>(s.lfsr) * (dots_y * 256)) >> 16), 102, 16384);
    }
}

// A dot's level 0..15: the field bilinearly sampled at its centre, and the strike's flash.
inline u32 target(const DisplayState& s, u32 i, u32 j, i32 flash) {
    const opxy::i16* v = s.v[s.side];
    const u32 qx = s.col_q8[i], qy = s.row_q8[j];
    const u32 x0 = qx >> 8, y0 = qy >> 8;
    const u32 x1 = x0 + 1 < s.nx ? x0 + 1 : x0, y1 = y0 + 1 < s.ny ? y0 + 1 : y0;
    const i32 fx = static_cast<i32>(qx & 255), fy = static_cast<i32>(qy & 255);
    const i32 top = (v[y0 * s.nx + x0] * (256 - fx) + v[y0 * s.nx + x1] * fx) >> 8;
    const i32 bottom = (v[y1 * s.nx + x0] * (256 - fx) + v[y1 * s.nx + x1] * fx) >> 8;
    const i32 mean = (top * (256 - fy) + bottom * fy) >> 8;
    i32 c = (mean * kGain) >> 4;  // a grown spot's core reads as full; the channels between stay dark
    c += (c * flash) >> 15;          // the strike flashes brighter
    return static_cast<u32>((clip15(c) * 15 + 16384) >> 15);
}

}  // namespace screen

inline void display_reset(DisplayState& state) {
    state.notes.reset();
    state.started = 0;  // the next frame re-seeds and places every dot
}

inline void display(DisplayState& s, const opxy::SynthScreenInput& in, Frame& frame) {
    using namespace screen;
    const i32 elapsed = opxy::draw::clamp(in.elapsed(), 0, 102);
    const u32 zq = 6 + ((static_cast<u32>(amount15(in.slots()[0])) * 6 + 16384) >> 15);
    bool redraw_all = false;
    if (!s.started) {  // first frame after reset: the rest shape, every dot placed
        if (!s.lfsr) s.lfsr = 0xace1u;
        s.nx = 0; s.side = 0;
        resize(s, zq);
        s.serial = in.noteSerial();
        s.awake = 0; s.fade = 0; s.phase = 0; s.flash = 0; s.wander_x = s.wander_y = 0;
        strike(s, in, 22937);
        s.started = 1;
        redraw_all = true;
    }
    if (zq != s.zq) resize(s, zq);

    s.notes.update(in);
    const bool held = in.heldNotes().valueOr(opxy::draw::notes_unavailable) > 0 && in.heldNotes().valueOr(opxy::draw::notes_unavailable) <= 128;
    if (in.noteSerial() != s.serial) {
        s.serial = in.noteSerial();
        strike(s, in, 14746 + (((bite_q31 >> 16) * 18021) >> 15));  // 0.45 + 0.55·bite, the voice's
        s.flash = in.reducedMotion() ? 0 : bite_q31 >> 16;
        s.phase = 1;
        s.awake = 1536;
    }
    if (held) { s.phase = 1; s.awake = 1536; }
    if (s.phase) {
        // Diffuse: the seeds wander, up to about two dots at 100, and the feed rate jitters.
        const i32 drift = amount15(in.slots()[1]);
        s.lfsr = step(s.lfsr);
        s.wander_x += ((static_cast<i32>(s.lfsr & 255) - 128) * drift >> 15) - (s.wander_x >> 5);
        s.lfsr = step(s.lfsr);
        s.wander_y += ((static_cast<i32>(s.lfsr & 255) - 128) * drift >> 16) - (s.wander_y >> 5);
        // Feed, while held: now and then a new spot somewhere, as the voice's living filter seeds its ring
        // (up to about one a second at full).
        const i32 feed = amount15(in.slots()[3]);
        if (held && feed) {
            s.lfsr = step(s.lfsr);
            if (static_cast<i32>(s.lfsr) < ((feed >> 5) * elapsed) >> 5) {
                s.lfsr = step(s.lfsr);
                const i32 x = static_cast<i32>((static_cast<u32>(s.lfsr) * (dots_x * 256)) >> 16);
                s.lfsr = step(s.lfsr);
                seed(s, x, static_cast<i32>((static_cast<u32>(s.lfsr) * (dots_y * 256)) >> 16), 205, 22937);
            }
        }
        // Growing: k at kGrow, in the labyrinth regime (spots split and join into mazes). Dissolving: k
        // ramps to .074 over 2.5 s (a fixed rate either holds or collapses in under half a second; the
        // ramp shrinks the colony in stages).
        const i32 k = s.phase == 1 ? kGrow : kGrow + (((s.fade < 2560 ? s.fade : 2560) * (kDissolve - kGrow)) >> 11) * 4 / 5;
        const i32 steps = in.reducedMotion() ? 2 : opxy::draw::clamp((elapsed * 240) >> 10, 1, 8);
        for (i32 n = 0; n < steps; ++n) {
            s.lfsr = step(s.lfsr);
            grow(s, kFeed + ((((static_cast<i32>(s.lfsr) - 32768) * 66) >> 15) * drift >> 15), k);
        }
        if (s.phase == 1 && !held) {
            s.awake -= elapsed;
            if (s.awake <= 0) { s.phase = 2; s.fade = 0; }
        } else if (s.phase == 2) {
            s.fade += elapsed;
            i32 most = 0;
            for (u32 c = 0; c < s.nx * s.ny; ++c) most = s.v[s.side][c] > most ? s.v[s.side][c] : most;
            if (most < 1638 || s.fade > 4096) {  // dissolved: back to the seed spots, then still
                for (u32 c = 0; c < s.nx * s.ny; ++c) { s.u[s.side][c] = 32767; s.v[s.side][c] = 0; }
                strike(s, in, 22937);
                s.phase = 0;
            }
        }
    }
    if (s.flash) { s.flash -= (s.flash * elapsed * 9) >> 10; if (s.flash < 64) s.flash = 0; s.settled = 0; }

    if (s.settled && !redraw_all) return;
    // Largest change first: dots that differ go into four buckets by |change| (>= 8, 4, 2, 1),
    // scanned from a rotating start; up to 16 redraw, biggest first. Entries pack i, j and level.
    opxy::u16 bucket[4][redraw_budget];
    u32 fill[4] = {0, 0, 0, 0}, differing = 0;
    u32 i = s.cursor_i, j = s.cursor_j;
    for (u32 seen = 0; seen < dot_count; ++seen) {
        const u32 k = j * dots_x + i;
        const u32 level = target(s, i, j, s.flash);
        const u32 was = s.drawn[k], d = level > was ? level - was : was - level;
        if (redraw_all) {
            s.drawn[k] = static_cast<opxy::u8>(level);
            if (level) opxy::draw::place(frame, first_dot + k, left_q10 + static_cast<i32>(i) * pitch_q10, top_q10 + static_cast<i32>(j) * pitch_q10,
                                         level_scale[level], level_shade[level], opxy::draw::Paint::fill_and_stroke);
            else opxy::draw::hide(frame, first_dot + k);
        } else if (d) {
            ++differing;
            const u32 b = d >= 8 ? 0 : d >= 4 ? 1 : d >= 2 ? 2 : 3;
            if (fill[b] < redraw_budget) bucket[b][fill[b]++] = static_cast<opxy::u16>(i | j << 6 | level << 10);
        }
        if (++i == dots_x) { i = 0; j = j + 1 == dots_y ? 0 : j + 1; }
    }
    u32 changed = 0;
    for (u32 b = 0; b < 4; ++b)
        for (u32 e = 0; e < fill[b] && changed < redraw_budget; ++e, ++changed) {
            const u32 di = bucket[b][e] & 63, dj = (bucket[b][e] >> 6) & 15, level = bucket[b][e] >> 10, k = dj * dots_x + di;
            s.drawn[k] = static_cast<opxy::u8>(level);
            if (level) opxy::draw::place(frame, first_dot + k, left_q10 + static_cast<i32>(di) * pitch_q10, top_q10 + static_cast<i32>(dj) * pitch_q10,
                                         level_scale[level], level_shade[level], opxy::draw::Paint::fill_and_stroke);
            else opxy::draw::hide(frame, first_dot + k);
        }
    // The next frame's scan starts a row and five columns on, so no corner always waits.
    s.cursor_i += 5; if (s.cursor_i >= dots_x) s.cursor_i -= dots_x;
    s.cursor_j = s.cursor_j + 1 == dots_y ? 0 : s.cursor_j + 1;
    if (!differing && !s.phase && !s.flash) s.settled = 1;
}
}
