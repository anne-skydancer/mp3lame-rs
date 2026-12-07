# `mp3lame-rs`

Safe (`#![forbid(unsafe_code)]`), zero-C-dependency pure-Rust port of **`libmp3lame 3.100`** (MPEG-1 / MPEG-2 / MPEG-2.5 Layer III audio encoder).

Built as a standalone crate and as the target native MP3 broadcast encoder for [**Shostakovich**](https://github.com/anne-skydancer/shostakovich), with a focus on real-time zero-allocation frame encoding, gapless LAME/Xing delay signaling, and full GPSYCHO psychoacoustic fidelity on classical and orchestral material.

## Design Goals

- **`100%` Safe Rust (`#![forbid(unsafe_code)]`):** Zero C/FFI toolchain requirements; cross-compiles cleanly to FreeBSD, Linux (`musl` and `glibc`), Windows, and macOS with plain `cargo build`.
- **Real-Time Broadcast Ready:** Pre-allocated internal state with zero heap allocations on the steady-state frame-encode path.
- **Psychoacoustic Parity with LAME 3.100:** Direct, module-by-module port of LAME's polyphase filterbank, MDCT, `GPSYCHO` transient/tonality model, Mid/Side joint stereo, bit reservoir, andCBR / ABR / `vbr_mtrh` quantization loops.

## Roadmap

See [docs/PORTING_PLAN.md](docs/PORTING_PLAN.md) for the 6-milestone porting and differential verification plan against reference C `libmp3lame 3.100`.

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`) — see [LICENSE](LICENSE).
