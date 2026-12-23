#pragma once
#include <opxy/hardware/AudioFormat.hpp>

namespace reaction {
const unsigned living_cells = 16;  // the voice's living filter: a Gray-Scott ring
// The strike's bite: the filter envelope's depth (the old Bite control's 0.6), Q31; the screen's flash too.
const opxy::i32 bite_q31 = 1288490189;
// Smoothed controls, in definition order: canopy, diffuse, root, feed.
enum Smoothed { s_canopy, s_diffuse, s_root, s_feed, smoothed_count };

struct Voice {
    opxy::u32 phase;        // the saw pair's one accumulator
    opxy::u32 offset;       // the second saw's phase lead; grows by the detune each block
    opxy::u32 root_phase;   // the root's sine, an octave below the note
    opxy::i32 ic1, ic2;     // SVF integrators
    opxy::i32 benv;         // the strike's filter envelope, Q31
    opxy::i32 walk;         // diffuse random walk, Q31
    opxy::i32 living;       // the living ring's activity, glided per block, Q15
    opxy::i32 smooth[smoothed_count];                  // Q31
    opxy::i32 mix[opxy::block_frames];                 // block scratch: the audio stack is tight
    opxy::i16 cell_u[living_cells], cell_v[living_cells];  // living filter field, Q15
    opxy::u16 lfsr;
    opxy::u8 primed, cell_tick;
};
// State shared by every voice; empty when voices share nothing.
struct Shared {};
}
