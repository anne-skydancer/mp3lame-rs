// SPDX-License-Identifier: GPL-3.0-or-later
// Layer III frame header geometry, granule info (`gr_info`), and side info (`III_side_info_t`).

use crate::tables::{
    BITRATE_TABLE, NORM_TYPE, SBMAX_L, SBMAX_S, SFBMAX, SHORT_TYPE, ScalefacBand,
    sample_rate_indices,
};
use crate::{ChannelMode, MpegVersion};

/// Psychoacoustic masking thresholds & energies per scale-factor band (`l3side.h:III_psy_xmin`).
#[derive(Debug, Clone, Copy)]
pub struct PsyXmin {
    /// Long-block energy or masking threshold (`0..22`).
    pub l: [f32; SBMAX_L],
    /// Short-block energy or masking threshold (`[sfb][window]`).
    pub s: [[f32; 3]; SBMAX_S],
}

impl Default for PsyXmin {
    fn default() -> Self {
        Self {
            l: [0.0; SBMAX_L],
            s: [[0.0; 3]; SBMAX_S],
        }
    }
}

/// Combined psychoacoustic threshold and signal energy ratio (`l3side.h:III_psy_ratio`).
#[derive(Debug, Clone, Copy, Default)]
pub struct PsyRatio {
    /// Per-band masking threshold (`thm`).
    pub thm: PsyXmin,
    /// Per-band signal energy (`en`).
    pub en: PsyXmin,
}

/// Per-granule, per-channel Layer III coding parameters (`l3side.h:gr_info`).
#[derive(Debug, Clone)]
pub struct GranuleInfo {
    /// MDCT spectral coefficients (`576` lines).
    pub xr: [f32; 576],
    /// Quantized integer spectral magnitudes (`0..=8206`, sign taken from `xr`).
    pub l3_enc: [i32; 576],
    /// Scale-factor indices (`0..=15` or `-1` when `scfsi` reuses granule 0).
    pub scalefac: [i32; SFBMAX],
    /// Maximum `|xr|^(3/4)` value across all 576 lines.
    pub xrpow_max: f32,

    /// Total bits used by scale factors (`part2_length`) + Huffman data (`part3`).
    pub part2_3_length: i32,
    /// Number of Huffman-coded pairs in the `big_values` region (`0..=288`).
    pub big_values: usize,
    /// Number of 4-tuples (`quads`) in the `count1` (`{-1, 0, 1}`) region.
    pub count1: usize,
    /// 8-bit global quantizer step size (`0..=255`).
    pub global_gain: i32,
    /// Scale-factor bit-width selector (`0..=15` in MPEG-1; `0..=511` in MPEG-2 LSF).
    pub scalefac_compress: usize,
    /// Window block type (`NORM_TYPE`, `START_TYPE`, `SHORT_TYPE`, `STOP_TYPE`).
    pub block_type: usize,
    /// Mixed long/short block flag (`0` or `1`).
    pub mixed_block_flag: usize,
    /// Huffman table indices selected for the 3 `big_values` sub-regions.
    pub table_select: [usize; 3],
    /// Short-block per-window gain offsets (`0..=7`, plus sentinel index 3 = 0).
    pub subblock_gain: [i32; 4],
    /// Sub-region 0 scale-factor band count minus 1 (`0..=15`).
    pub region0_count: usize,
    /// Sub-region 1 scale-factor band count minus 1 (`0..=7`).
    pub region1_count: usize,
    /// High-frequency pre-emphasis flag (`0` or `1`, MPEG-1 long blocks).
    pub preflag: usize,
    /// Scale-factor step multiplier (`0` = 0.5 dB/step, `1` = 1.0 dB/step).
    pub scalefac_scale: usize,
    /// `count1` quad codebook selector (`0` = table 32, `1` = table 33).
    pub count1table_select: usize,

    /// Number of bits used by scale factors (`part2`).
    pub part2_length: i32,
    /// Number of long-block scale-factor bands in this granule (`22`, `8`/`6` mixed, or `0` short).
    pub sfb_lmax: usize,
    /// Starting short-block scale-factor band index (`SBMAX_S` for pure long blocks).
    pub sfb_smin: usize,
    /// Number of long psychoacoustic bands (`21` for long, `0` for short).
    pub psy_lmax: usize,
    /// Total active scale-factor entries (`21` long, `36` short).
    pub sfbmax: usize,
    /// Total active psychoacoustic bands (`21` long, `36` short).
    pub psymax: usize,
    /// Boundary index dividing `slen1` and `slen2` scale-factor groups (`11` long, `18` short).
    pub sfbdivide: usize,
    /// Number of MDCT lines in each active scale-factor band (`0..SFBMAX`).
    pub width: [usize; SFBMAX],
    /// Short-block window index (`0..=2`) for each active band (`0` for long bands).
    pub window: [usize; SFBMAX],
    /// Bits used by the `count1` quad region.
    pub count1bits: i32,
    /// MPEG-2 LSF partition counts (`nr_of_sfb_block` row).
    pub sfb_partition_table: [usize; 4],
    /// MPEG-2 LSF per-partition bit widths (`slen[0..4]`).
    pub slen: [usize; 4],
    /// Highest non-zero spectral index (`0..=576`).
    pub max_nonzero_coeff: usize,
    /// Flag per band indicating energy above psychoacoustic cutoff.
    pub energy_above_cutoff: [bool; SFBMAX],
}

impl Default for GranuleInfo {
    fn default() -> Self {
        Self {
            xr: [0.0; 576],
            l3_enc: [0; 576],
            scalefac: [0; SFBMAX],
            xrpow_max: 0.0,
            part2_3_length: 0,
            big_values: 0,
            count1: 0,
            global_gain: 210,
            scalefac_compress: 0,
            block_type: NORM_TYPE,
            mixed_block_flag: 0,
            table_select: [0; 3],
            subblock_gain: [0; 4],
            region0_count: 0,
            region1_count: 0,
            preflag: 0,
            scalefac_scale: 0,
            count1table_select: 0,
            part2_length: 0,
            sfb_lmax: SBMAX_L - 1,
            sfb_smin: SBMAX_S,
            psy_lmax: SBMAX_L - 1,
            sfbmax: SBMAX_L - 1,
            psymax: SBMAX_L - 1,
            sfbdivide: 11,
            width: [0; SFBMAX],
            window: [0; SFBMAX],
            count1bits: 0,
            sfb_partition_table: [0; 4],
            slen: [0; 4],
            max_nonzero_coeff: 0,
            energy_above_cutoff: [false; SFBMAX],
        }
    }
}

impl GranuleInfo {
    /// Initializes band geometry (`width`, `window`, `sfbmax`, `sfbdivide`) for `block_type`
    /// matching LAME `init_outer_loop` (`quantize.c`).
    pub fn init_block_geometry(&mut self, sfb: &ScalefacBand) {
        self.scalefac = [0; SFBMAX];
        self.subblock_gain = [0; 4];
        self.preflag = 0;
        self.scalefac_scale = 0;

        if self.block_type == SHORT_TYPE {
            // Pure 3-window short block (interleaved 3 windows per short sfb)
            self.sfb_lmax = 0;
            self.sfb_smin = 0;
            self.psy_lmax = 0;
            self.sfbmax = 3 * (SBMAX_S - 1); // 36 coded short scalefactors; bands 36..39 = sfb12
            self.psymax = 3 * (SBMAX_S - 1);
            self.sfbdivide = 18;
            let mut j = 0;
            for b in 0..SBMAX_S {
                let w = sfb.s[b + 1] - sfb.s[b];
                for win in 0..3 {
                    self.width[j] = w;
                    self.window[j] = win;
                    j += 1;
                }
            }
        } else {
            // Long, Start, or Stop block (22 long sfb bands covering 576 lines)
            self.sfb_lmax = SBMAX_L - 1; // 21 coded scalefactors; band 21 = sfb21
            self.sfb_smin = SBMAX_S;
            self.psy_lmax = SBMAX_L - 1;
            self.sfbmax = SBMAX_L - 1;
            self.psymax = SBMAX_L - 1;
            self.sfbdivide = 11;
            for b in 0..SBMAX_L {
                self.width[b] = sfb.l[b + 1] - sfb.l[b];
                self.window[b] = 0;
            }
            for slot in &mut self.window[SBMAX_L..SFBMAX] {
                *slot = 3;
            }
        }
    }
}

/// Complete frame side information across up to 2 granules x 2 channels (`l3side.h:III_side_info_t`).
#[derive(Debug, Clone, Default)]
pub struct SideInfo {
    /// Granule coding info `[gr][ch]`.
    pub tt: [[GranuleInfo; 2]; 2],
    /// Bit-reservoir negative byte offset (`0..=511` in MPEG-1; `0..=255` in MPEG-2/2.5).
    pub main_data_begin: usize,
    /// Private bits in side information.
    pub private_bits: u8,
    /// Pre-drain padding bits subtracted from reservoir before main data.
    pub resv_drain_pre: i32,
    /// Post-drain stuffing bits written at end of main data.
    pub resv_drain_post: i32,
    /// MPEG-1 scale-factor sharing flags `[ch][0..4]` between granule 0 and granule 1.
    pub scfsi: [[u8; 4]; 2],
}

/// Computed byte/bit layout of a single MPEG Layer III frame at a specific `bitrate_index`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FrameLayout {
    /// MPEG audio version.
    pub version: MpegVersion,
    /// Sample rate in Hz.
    pub sample_rate_hz: u32,
    /// Number of output channels (`1` or `2`).
    pub channels: usize,
    /// 4-bit header `bitrate_index` (`1..=14`).
    pub bitrate_index: usize,
    /// Bitrate in kbps.
    pub bitrate_kbps: u16,
    /// Frame padding byte (`0` or `1`).
    pub padding: usize,
    /// Total frame length in bytes (header + sideinfo + main_data slots).
    pub frame_bytes: usize,
    /// Header + sideinfo length in bytes (`4 + 17` or `4 + 32` for MPEG-1; `4 + 9` or `4 + 17` for MPEG-2/2.5).
    pub header_and_sideinfo_bytes: usize,
    /// Available `main_data` payload bytes in this physical frame.
    pub main_data_bytes: usize,
    /// Mean main-data bits available per granule across all channels.
    pub mean_bits_per_granule: i32,
}

impl FrameLayout {
    /// Computes the exact ISO/LAME byte & bit layout for a frame, updating `slot_lag` fractional padding.
    pub fn compute(
        version: MpegVersion,
        sample_rate_hz: u32,
        channel_mode: ChannelMode,
        bitrate_index: usize,
        slot_lag: &mut f64,
    ) -> Self {
        let channels = match channel_mode {
            ChannelMode::Mono => 1,
            ChannelMode::Stereo | ChannelMode::JointStereo => 2,
        };
        let ver_idx = match version {
            MpegVersion::Mpeg2 => 0,
            MpegVersion::Mpeg1 => 1,
            MpegVersion::Mpeg2_5 => 2,
        };
        let bitrate_kbps = BITRATE_TABLE[ver_idx][bitrate_index] as u16;
        let granules = version.granules_per_frame();

        // WholeBytes = (samples_per_frame / 8) * bitrate_bps / sample_rate
        // For MPEG-1: 144 * 1000 * kbps / sr; for MPEG-2/2.5: 72 * 1000 * kbps / sr
        let mult = if version == MpegVersion::Mpeg1 { 144_000u64 } else { 72_000u64 };
        let exact_slots = (mult * u64::from(bitrate_kbps)) as f64 / f64::from(sample_rate_hz);
        let whole_slots = exact_slots.floor() as usize;
        let frac_slots = exact_slots - (whole_slots as f64);

        let padding = if frac_slots > 0.0 {
            if *slot_lag >= (frac_slots - 1.0) {
                *slot_lag += frac_slots - 1.0;
                1
            } else {
                *slot_lag += frac_slots;
                0
            }
        } else {
            0
        };

        let frame_bytes = whole_slots + padding;
        let header_and_sideinfo_bytes = match (version, channels) {
            (MpegVersion::Mpeg1, 1) => 4 + 17,
            (MpegVersion::Mpeg1, _) => 4 + 32,
            (_, 1) => 4 + 9,
            (_, _) => 4 + 17,
        };
        let main_data_bytes = frame_bytes.saturating_sub(header_and_sideinfo_bytes);
        let mean_bits_per_granule = ((main_data_bytes * 8) / granules) as i32;

        Self {
            version,
            sample_rate_hz,
            channels,
            bitrate_index,
            bitrate_kbps,
            padding,
            frame_bytes,
            header_and_sideinfo_bytes,
            main_data_bytes,
            mean_bits_per_granule,
        }
    }

    /// Encodes the 32-bit big-endian MPEG Layer III frame sync + header word (`bitstream.c:encodeSideInfo2`).
    pub fn encode_header_bytes(&self, channel_mode: ChannelMode, mode_ext: u8) -> [u8; 4] {
        let (_, srate_idx) = sample_rate_indices(self.sample_rate_hz).unwrap_or((1, 1));
        // 11-bit frame sync (0xFFE0) + 2-bit MPEG audio version ID:
        //   11 = MPEG-1, 10 = MPEG-2, 00 = MPEG-2.5
        let ver_bits: u8 = match self.version {
            MpegVersion::Mpeg1 => 0b11,
            MpegVersion::Mpeg2 => 0b10,
            MpegVersion::Mpeg2_5 => 0b00,
        };
        // Layer III = 01, protection_bit = 1 (no CRC16)
        let b0 = 0xFF;
        let b1 = 0xE0 | (ver_bits << 3) | (0b01 << 1) | 0x01;
        let b2 = ((self.bitrate_index as u8 & 0x0F) << 4)
            | ((srate_idx & 0x03) << 2)
            | ((self.padding as u8 & 0x01) << 1);
        let ch_bits: u8 = match channel_mode {
            ChannelMode::Stereo => 0b00,
            ChannelMode::JointStereo => 0b01,
            ChannelMode::Mono => 0b11,
        };
        // copyright = 0, original = 1 (LAME default `cfg.original = 1`), emphasis = 00
        let ext = if channel_mode == ChannelMode::JointStereo { mode_ext & 0x03 } else { 0 };
        let b3 = (ch_bits << 6) | (ext << 4) | 0x04;
        [b0, b1, b2, b3]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tables::bitrate_index;

    #[test]
    fn mpeg1_48khz_192kbps_and_320kbps_frame_geometry_matches_iso() {
        let mut lag = 0.0;
        let idx192 = bitrate_index(MpegVersion::Mpeg1, 192).unwrap();
        let f192 = FrameLayout::compute(
            MpegVersion::Mpeg1,
            48_000,
            ChannelMode::JointStereo,
            idx192,
            &mut lag,
        );
        // 144_000 * 192 / 48_000 = 576 bytes exact (zero padding at 48 kHz!)
        assert_eq!(f192.frame_bytes, 576);
        assert_eq!(f192.padding, 0);
        assert_eq!(f192.header_and_sideinfo_bytes, 36);
        assert_eq!(f192.main_data_bytes, 540);
        assert_eq!(f192.mean_bits_per_granule, 2160);

        let hdr = f192.encode_header_bytes(ChannelMode::JointStereo, 2);
        assert_eq!(hdr[0], 0xFF);
        assert_eq!(hdr[1], 0xFB); // MPEG-1, Layer III, no CRC

        let idx320 = bitrate_index(MpegVersion::Mpeg1, 320).unwrap();
        let f320 = FrameLayout::compute(
            MpegVersion::Mpeg1,
            48_000,
            ChannelMode::JointStereo,
            idx320,
            &mut lag,
        );
        // 144_000 * 320 / 48_000 = 960 bytes exact
        assert_eq!(f320.frame_bytes, 960);
    }

    #[test]
    fn mpeg1_44100_128kbps_alternates_417_and_418_byte_padding_cleanly() {
        let idx128 = bitrate_index(MpegVersion::Mpeg1, 128).unwrap();
        let mut lag = 0.0;
        let mut total_bytes = 0usize;
        for _ in 0..441 {
            let fl = FrameLayout::compute(
                MpegVersion::Mpeg1,
                44_100,
                ChannelMode::JointStereo,
                idx128,
                &mut lag,
            );
            assert!(fl.frame_bytes == 417 || fl.frame_bytes == 418);
            total_bytes += fl.frame_bytes;
        }
        // Across 441 frames (11.52s), exact bytes = 441 * 144_000 * 128 / 44_100 = 184_320 bytes!
        assert_eq!(total_bytes, 184_320);
    }
}
