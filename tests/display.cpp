// Reaction's screen checks: every frame valid, still at rest, and the redraw (nodes changed from
// the previous frame) within the 16-dot budget while stabs play, at default and heaviest settings.
#include "../display.cpp"
#include <cstdio>
#include <cstring>

namespace {
using opxy::i32;
using opxy::u32;
int failures = 0;

void check(bool ok, const char* what) {
    if (!ok) { std::printf("FAIL %s\n", what); ++failures; }
}

opxy::i32 q31(double x) { return x >= 1 ? 0x7fffffff : static_cast<opxy::i32>(x * 2147483647.0); }

// Plays `seconds` at 30 frames a second, a stab every 0.5 s held for 0.2 s when `stabs`; returns the
// average and peak nodes changed per frame over the last `measure` seconds.
struct Run { double average; u32 peak, rest_changes; bool valid, dissolved; };
Run run(const double (&controls)[8], bool stabs, double seconds, double measure) {
    static reaction::DisplayState state;
    static reaction::Frame frame, previous;
    std::memset(&state, 0, sizeof state);
    reaction::display_reset(state);
    opxy::draw::Input in;
    std::memset(&in, 0, sizeof in);
    for (u32 i = 0; i < 8; ++i) in.slots[i] = q31(controls[i]);
    for (u32 i = 0; i < 4; ++i) { in.parameters[i] = in.slots[i]; in.shown[i] = static_cast<opxy::u8>(i); }
    in.track = 1;
    in.elapsed = 34;  // 1/30 s, Q10
    Run r = {0, 0, 0, true, false};
    u32 measured = 0, total = 0;
    const u32 frames = static_cast<u32>(seconds * 30), from = static_cast<u32>((seconds - measure) * 30);
    for (u32 n = 0; n < frames; ++n) {
        const double t = n / 30.0, phase = t - static_cast<int>(t * 2) / 2.0;
        if (stabs && phase < 1 / 30.0) ++in.note_on_serial;
        in.held_notes = stabs && phase < 0.2 ? 1 : 0;
        previous = frame;
        reaction::display(state, opxy::SynthScreenInput{in, false, {}, {}, {}}, frame);
        r.valid = r.valid && opxy::draw::valid(frame);
        u32 changed = 0;
        for (u32 i = 0; i < reaction::Frame::node_count; ++i)
            changed += std::memcmp(&frame.nodes[i], &previous.nodes[i], sizeof frame.nodes[i]) != 0;
        if (n >= from && n) { total += changed; ++measured; r.peak = changed > r.peak ? changed : r.peak; }
    }
    r.average = measured ? double(total) / measured : 0;
    // Then nothing plays: the colony grows 1.5 s more, dissolves (up to 4 s) back to the seed
    // spots and freezes; once the dots catch up, frames must stop changing.
    in.held_notes = 0;
    for (u32 n = 0; n < 210; ++n) reaction::display(state, opxy::SynthScreenInput{in, false, {}, {}, {}}, frame);
    r.dissolved = state.phase == 0;
    for (u32 n = 0; n < 30; ++n) {
        previous = frame;
        reaction::display(state, opxy::SynthScreenInput{in, false, {}, {}, {}}, frame);
        for (u32 i = 0; i < reaction::Frame::node_count; ++i)
            r.rest_changes += std::memcmp(&frame.nodes[i], &previous.nodes[i], sizeof frame.nodes[i]) != 0;
    }
    return r;
}
}

int main() {
    const double defaults[8] = {.32, .35, .2, .3, 0, 0, 0, 0};
    const double heaviest[8] = {1, 1, 1, 1, 0, 0, 0, 0};  // finest scale, most wander, Root's ring, most Feed
    const Run a = run(defaults, true, 8, 6), b = run(heaviest, true, 8, 6), c = run(defaults, false, 4, 3);
    std::printf("  screen: defaults avg %.1f peak %u, heaviest avg %.1f peak %u nodes a frame; at rest %u, %u changes\n",
                a.average, a.peak, b.average, b.peak, a.rest_changes, c.rest_changes);
    check(a.valid && b.valid && c.valid, "screen: an invalid frame");
    check(a.peak <= 16 && b.peak <= 16, "screen: more than 16 dots redrawn in a frame");
    check(a.rest_changes == 0 && b.rest_changes == 0 && c.rest_changes == 0, "screen: moves at rest");
    check(a.average > 2, "screen: barely moves while stabs play");
    check(a.dissolved && b.dissolved, "screen: the colony has not dissolved 7 s after the last note");
    if (!failures) std::puts("PASS reaction screen tests");
    return failures ? 1 : 0;
}
