# `mp3lame-rs`

Safe (`#![forbid(unsafe_code)]`), zero-runtime-dependency pure-Rust port of **`libmp3lame`** (MPEG-1 / MPEG-2 / MPEG-2.5 Layer III audio encoder).

Built both as a standalone Rust crate and as the **Classical & Acoustic Reference** MP3 broadcast encoder for [**Shostakovich**](https://github.com/anne-skydancer/shostakovich), focusing on zero steady-state allocations, exact `nspsytune` / `vbrpsy` psychoacoustic fidelity on polyphonic orchestral and chamber repertoire, true short-block transient pre-echo suppression, and gapless Xing/LAME delay signaling.

## Features

- **`100%` Safe Rust (`#![forbid(unsafe_code)]`, zero runtime `[dependencies]`):** No C compiler, NASM, or FFI required; builds offline anywhere `rustc` runs (FreeBSD jails, hardened Linux chroots, macOS, Windows).
- **Complete MPEG-1 / MPEG-2 / MPEG-2.5 Layer III Coverage:** All 9 ISO/FhG sample rates (`48`, `44.1`, `32`, `24`, `22.05`, `16`, `12`, `11.025`, `8 kHz`) across `JointStereo`, `Stereo`, and `Mono`.
- **Full `nspsytune` & `vbrpsy` Psychoacoustic Engine (`src/psymodel.rs`):**
  - Ronald Mayer / Takehiro Tominaga radix-4 Fast Hartley Transform (`1024`-pt Blackman long window + `3 × 256`-pt Hann short windows).
  - Bark-partition additive simultaneous masking (`vbrpsy_mask_add`) with Gabriel Bouvigne's `ATHtype 4` equal-loudness curve and dynamic quiet-passage ATH auto-leveling.
  - 21-tap `fs/4` high-pass transient attack detector and 1-granule lookahead `NORM → START → SHORT → STOP → NORM` window switching (>46 dB pre-echo suppression on harpsichord/percussive attacks).
  - Johnston–Ferreira + Naoki Shibata `ns_msfix` Mid/Side joint-stereo threshold & perceptual-entropy mode switching.
- **CBR, ABR, and `vbr_mtrh` (`VBR-new`) Rate Control (`src/quantize.rs`, `src/vbr.rs`, `src/huffman.rs`):**
  - Segher Boessenkool / Takehiro Tominaga non-uniform `|xr|^(3/4) + adj43` quantizer, 34 ISO Huffman codebooks, exhaustive 3-region `best_huffman_divide`, `scalefac_scale` / `subblock_gain` / `preflag` search, and `scfsi` granule scale-factor sharing.
- **Bit Reservoir & Gapless `Xing` / `Info` + `LAME3.100` Tag (`src/reservoir.rs`, `src/bitstream.rs`, `src/xing.rs`):**
  - Exact `main_data_begin` back-pointer assembly, `flush_nogap` live-stream boundary flushing, 100-point VBR seek TOC, 24-bit `enc_delay` (`576`) + `enc_padding` descriptor, and reflected CRC-16/ARC verification.

## Quick Start

```rust
use mp3lame_rs::{ChannelMode, EncoderConfig, LameEncoder, RateMode};

let mut encoder = LameEncoder::new(EncoderConfig {
    sample_rate_hz: 48_000,
    channel_mode: ChannelMode::JointStereo,
    rate_mode: RateMode::Cbr { kbps: 192 },
    quality: 2,
    write_xing_lame_tag: false,
})?;

let pcm_48k_stereo = vec![0.0_f32; 1152 * 2];
let mut mp3_out = Vec::new();
encoder.encode_interleaved_f32(&pcm_48k_stereo, &mut mp3_out)?;
encoder.flush(&mut mp3_out)?;
# Ok::<(), mp3lame_rs::EncodeError>(())
```

## Module Map

| Module | Upstream Reference | Responsibility |
| --- | --- | --- |
| `src/tables.rs` | `tables.c`, `util.c`, `quantize_pvt.c` | Scale-factor bands, `freq2bark`, `ATHformula_GB`, `pow43`/`adj43`, 34 Huffman tables |
| `src/frame.rs` | `l3side.h`, `encoder.h` | Frame geometry, `GranuleInfo`, `SideInfo` |
| `src/fft.rs` | `fft.c` | Radix-4 FHT (`1024`-pt Blackman & `3 × 256`-pt Hann) |
| `src/mdct.rs` | `newmdct.c` | 32-subband polyphase analysis filterbank, `18`-pt/`6`-pt MDCT, aliasing butterflies |
| `src/psymodel.rs` | `psymodel.c`, `presets.c` | `nspsytune` / `vbrpsy` masking, transient block switching, Mid/Side stereo |
| `src/huffman.rs` | `takehiro.c` | `x^(3/4)` quantization, codebook/region optimization, `scfsi` sharing |
| `src/quantize.rs` | `quantize_pvt.c`, `quantize.c` | `calc_xmin`, `calc_noise`, `outer_loop`, `CBR` & `ABR` iteration loops |
| `src/vbr.rs` | `vbrquantize.c` | `vbr_mtrh` (`VBR-new`) noise-target scale-factor search & distribution flattening |
| `src/reservoir.rs` | `reservoir.c` | Layer III bit reservoir accounting and ancillary bit draining |
| `src/bitstream.rs` | `bitstream.c` | Header ring buffer, `main_data_begin` interleaving, Huffman bitstream writer |
| `src/xing.rs` | `VbrTag.c` | `Xing`/`Info` seek TOC, `LAME3.100` gapless delay/padding tag, CRC-16 |

## License

Distributed under the **GNU General Public License v3.0 or later** (`GPL-3.0-or-later`) — see [LICENSE](LICENSE).
