# `mp3lame-rs` Porting & Qualification Plan

**Goal:** A 100% safe (`#![forbid(unsafe_code)]`), zero-C-dependency Rust port of `libmp3lame 3.100`, engineered for real-time radio streaming (including the [Shostakovich](https://github.com/anne-skydancer/shostakovich) broadcast platform) and uncompromising classical/orchestral psychoacoustic fidelity.

**License:** GNU General Public License v3.0 or later (`GPL-3.0-or-later`), compatible with upstream `libmp3lame` (`LGPL-2.0-or-later`).

---

## 1. Module-by-Module Mapping (`libmp3lame 3.100` → Safe Rust)

| Milestone | Upstream C Modules | Safe Rust Target Module | Verification Gate |
| --- | --- | --- | --- |
| **M1 — Tables & Framing** | `tables.c`, `encoder.h`, `l3side.h`, `util.c` | `src/tables.rs`, `src/frame.rs` | Exact ISO/IEC 11172-3 & 13818-3 bitrate, scale-factor band, and Huffman table parity. |
| **M2 — Filterbank, FFT & MDCT** | `fft.c`, `newmdct.c` | `src/fft.rs`, `src/mdct.rs` | Polyphase 32-subband analysis + 18/6-point window switching MDCT matching C `libmp3lame` within `1e-6` f32 tolerance. |
| **M3 — GPSYCHO Psychoacoustic Model** | `psymodel.c` | `src/psymodel.rs` | Perceptual entropy, tonality estimation, spreading functions, transient short-block attack detection (critical for strings/harpsichord pre-echo), and Mid/Side stereo switching thresholds matched against C `psymodel`. |
| **M4 — Quantization & Huffman Search** | `quantize_pvt.c`, `takehiro.c`, `quantize.c`, `vbrquantize.c` | `src/quantize.rs`, `src/huffman.rs`, `src/vbr.rs` | Outer/inner distortion-control loops, noise shaping, and optimal Huffman table selection (`takehiro` bit-counting) verified on synthetic and musical vectors. |
| **M5 — Bit Reservoir & BitstreamMux** | `reservoir.c`, `bitstream.c`, `VbrTag.c` | `src/reservoir.rs`, `src/bitstream.rs`, `src/xing.rs` | Valid decodable MPEG-1/2/2.5 Layer III frames, bit-reservoir `main_data_begin` back-pointers, CRC16, and LAME/Xing gapless encoder-delay + padding tags (`576` sample decoder delay + filterbank delay). |
| **M6 — Conformance, SIMD & Classical Qualification** | Whole pipeline | `tests/conformance/` + `benches/` | Frame-level conformance + PEAQ / BS.1770 / spectral diff suite against reference C `libmp3lame 3.100` across solo piano, string quartet, full symphony orchestra, harpsichord, applause, and speech; throughput benchmarked for multi-mount real-time streaming. |

---

## 2. Engineering Rules

1. **`#![forbid(unsafe_code)]`:** All pointer arithmetic in C `libmp3lame` is replaced by fixed-size arrays (`[f32; 576]`, `[f32; 1152]`) and bounded slices so bounds checks are elided by LLVM auto-vectorization without `unsafe`.
2. **Zero Allocations in Steady-State Frame Encoding:** All filterbank histories, psychoacoustic energy buffers, and bit-reservoir ring buffers are pre-allocated inside `LameEncoder::new()`—safe to drive from real-time broadcast worker threads with deterministic latency.
3. **Differential Harness Against Reference C `libmp3lame 3.100`:** An opt-in `dev-dependencies` differential test harness feeds identical PCM corpora into both `mp3lame-rs` and C `libmp3lame 3.100` (when present on the test machine) to assert stage-by-stage numerical equivalence and Symphonia/FFmpeg decode round-trip integrity.
