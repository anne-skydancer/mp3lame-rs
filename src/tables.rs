// SPDX-License-Identifier: GPL-3.0-or-later
// ISO/IEC 11172-3, ISO/IEC 13818-3, and LAME 3.100 Layer III tables & constants.

use crate::MpegVersion;

/// Default LAME encoder delay in PCM samples per channel.
pub const ENCDELAY: usize = 576;
/// Standard MPEG Layer III synthesis decoder delay in PCM samples per channel.
pub const DECDELAY: usize = 528;
/// Takehiro MDCT look-ahead delay in samples.
pub const MDCTDELAY: usize = 48;
/// FFT window offset (`224 + MDCTDELAY`).
pub const FFTOFFSET: usize = 224 + MDCTDELAY;
/// Trailing flush padding samples to guarantee final granule decoding.
pub const POSTDELAY: usize = 1152;

/// Number of polyphase filterbank subbands.
pub const SBLIMIT: usize = 32;
/// Maximum number of psychoacoustic bark partition bands.
pub const CBANDS: usize = 64;
/// Number of long-block psychoacoustic scale-factor bands (`0..21`).
pub const SBPSY_L: usize = 21;
/// Number of short-block psychoacoustic scale-factor bands (`0..12`).
pub const SBPSY_S: usize = 12;
/// Total number of long-block scale-factor bands (`0..22`, including `sfb21`).
pub const SBMAX_L: usize = 22;
/// Total number of short-block scale-factor bands (`0..13`, including `sfb12`).
pub const SBMAX_S: usize = 13;
/// Number of `sfb21` high-frequency pseudo-subbands (`nspsytune`).
pub const PSFB21: usize = 6;
/// Number of short-block `sfb12` pseudo-subbands (`nspsytune`).
pub const PSFB12: usize = 6;
/// Maximum number of scale-factor entries per granule (`SBMAX_S * 3`).
pub const SFBMAX: usize = SBMAX_S * 3;

/// Long-block psychoacoustic FFT size.
pub const BLKSIZE: usize = 1024;
/// Half-spectrum size for long-block FFT (`BLKSIZE / 2 + 1`).
pub const HBLKSIZE: usize = BLKSIZE / 2 + 1;
/// Short-block psychoacoustic FFT size.
pub const BLKSIZE_S: usize = 256;
/// Half-spectrum size for short-block FFT (`BLKSIZE_S / 2 + 1`).
pub const HBLKSIZE_S: usize = BLKSIZE_S / 2 + 1;

/// Normal long window block type (`block_type = 0`).
pub const NORM_TYPE: usize = 0;
/// Long-to-short transition start window (`block_type = 1`).
pub const START_TYPE: usize = 1;
/// Three-subblock short window (`block_type = 2`).
pub const SHORT_TYPE: usize = 2;
/// Short-to-long transition stop window (`block_type = 3`).
pub const STOP_TYPE: usize = 3;

/// Mid/Side channel coding mode: independent Left/Right (`mode_ext = 0`).
pub const MPG_MD_LR_LR: u8 = 0;
/// Mid/Side channel coding mode: Mid/Side joint stereo (`mode_ext = 2`).
pub const MPG_MD_MS_LR: u8 = 2;

/// Maximum quantized spectral line magnitude (`8191 + 15`).
pub const IXMAX_VAL: usize = 8206;
/// Size of precalculated `x^(4/3)` lookup tables.
pub const PRECALC_SIZE: usize = IXMAX_VAL + 2;
/// Maximum `global_gain` range (`256 + 1`).
pub const Q_MAX: usize = 257;
/// Extra headroom in `pow20` for `scalefac` + `preflag` + `subblock_gain`.
pub const Q_MAX2: usize = 116;
/// Sentinel large bit count used when quantization overflows `IXMAX_VAL`.
pub const LARGE_BITS: i32 = 100_000;
/// Maximum bits permitted for a single channel granule in LAME.
pub const MAX_BITS_PER_CHANNEL: i32 = 4095;
/// Maximum bits permitted across one granule.
pub const MAX_BITS_PER_GRANULE: i32 = 7680;
/// LAME `nspsytune` ATH scale offset in dB.
pub const NSATHSCALE: f32 = 100.0;

/// Number of Layer III Huffman tables (`0..33`, with `32..=33` for `count1` quads).
pub const HTN: usize = 34;

/// Bitrate lookup table `[version][bitrate_index]` in kbps (`0 = MPEG-2, 1 = MPEG-1, 2 = MPEG-2.5`).
pub const BITRATE_TABLE: [[i32; 16]; 3] = [
    [0, 8, 16, 24, 32, 40, 48, 56, 64, 80, 96, 112, 128, 144, 160, -1],
    [0, 32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 224, 256, 320, -1],
    [0, 8, 16, 24, 32, 40, 48, 56, 64, -1, -1, -1, -1, -1, -1, -1],
];

/// Sample-rate lookup table `[version][srate_index]` in Hz (`0 = MPEG-2, 1 = MPEG-1, 2 = MPEG-2.5`).
pub const SAMPLERATE_TABLE: [[i32; 4]; 3] = [
    [22_050, 24_000, 16_000, -1],
    [44_100, 48_000, 32_000, -1],
    [11_025, 12_000, 8_000, -1],
];

/// ISO/IEC 11172-3 section 2.4.2.7 `scfsi` scale-factor selection groups.
pub const SCFSI_BAND: [usize; 5] = [0, 6, 11, 16, 21];

/// ISO/IEC 11172-3 Table B.6 Layer III high-band pre-emphasis offsets.
pub const PRETAB: [i32; SBMAX_L] = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    1, 1, 1, 1, 2, 2, 3, 3, 3, 2, 0,
];

/// MPEG-1 `scalefac_compress` -> `slen1` bit width table.
pub const SLEN1_TAB: [usize; 16] = [0, 0, 0, 0, 3, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4];
/// MPEG-1 `scalefac_compress` -> `slen2` bit width table.
pub const SLEN2_TAB: [usize; 16] = [0, 1, 2, 3, 0, 1, 2, 3, 1, 2, 3, 1, 2, 3, 2, 3];

/// Precomputed MPEG-1 short-block scale-factor bit totals (`18*slen1 + 18*slen2`).
pub const SCALE_SHORT: [i32; 16] = [
    0, 18, 36, 54, 54, 36, 54, 72, 54, 72, 90, 72, 90, 108, 108, 126,
];
/// Precomputed MPEG-1 mixed-block scale-factor bit totals (`17*slen1 + 18*slen2`).
pub const SCALE_MIXED: [i32; 16] = [
    0, 18, 36, 54, 51, 35, 53, 71, 52, 70, 88, 69, 87, 105, 104, 122,
];
/// Precomputed MPEG-1 long-block scale-factor bit totals (`11*slen1 + 10*slen2`).
pub const SCALE_LONG: [i32; 16] = [
    0, 10, 20, 30, 33, 21, 31, 41, 32, 42, 52, 43, 53, 63, 64, 74,
];

/// ISO/IEC 13818-3 section 2.4.3.2 MPEG-2 LSF scale-factor partition counts.
pub const NR_OF_SFB_BLOCK: [[[usize; 4]; 3]; 6] = [
    [[6, 5, 5, 5], [9, 9, 9, 9], [6, 9, 9, 9]],
    [[6, 5, 7, 3], [9, 9, 12, 6], [6, 9, 12, 6]],
    [[11, 10, 0, 0], [18, 18, 0, 0], [15, 18, 0, 0]],
    [[7, 7, 7, 0], [12, 12, 12, 0], [6, 15, 12, 0]],
    [[6, 6, 6, 3], [12, 9, 9, 6], [6, 12, 9, 6]],
    [[8, 8, 5, 0], [15, 12, 9, 0], [6, 18, 9, 0]],
];

/// Scale-factor band boundary indices for long, short, and `nspsytune` pseudo-subbands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ScalefacBand {
    /// Long-block MDCT line boundaries (`0..=576`, 23 entries).
    pub l: [usize; SBMAX_L + 1],
    /// Short-block MDCT line boundaries (`0..=192`, 14 entries).
    pub s: [usize; SBMAX_S + 1],
    /// `sfb21` pseudo-subband boundaries (`l[21]..=576`, 7 entries).
    pub psfb21: [usize; PSFB21 + 1],
    /// Short-block `sfb12` pseudo-subband boundaries (`s[12]..=192`, 7 entries).
    pub psfb12: [usize; PSFB12 + 1],
}

impl ScalefacBand {
    /// Looks up and populates the complete scale-factor & pseudo-subband boundaries for `sample_rate_hz`.
    pub fn for_sample_rate(sample_rate_hz: u32) -> Option<Self> {
        let idx = match sample_rate_hz {
            22_050 => 0,
            24_000 => 1,
            16_000 => 2,
            44_100 => 3,
            48_000 => 4,
            32_000 => 5,
            11_025 => 6,
            12_000 => 7,
            8_000 => 8,
            _ => return None,
        };
        let (l, s) = SF_BAND_RAW[idx];
        let mut psfb21 = [0usize; PSFB21 + 1];
        let size21 = (576 - l[21]) / PSFB21;
        for (i, slot) in psfb21.iter_mut().enumerate().take(PSFB21) {
            *slot = l[21] + i * size21;
        }
        psfb21[PSFB21] = 576;

        let mut psfb12 = [0usize; PSFB12 + 1];
        let size12 = (s[13] - s[12]) / PSFB12;
        for (i, slot) in psfb12.iter_mut().enumerate().take(PSFB12) {
            *slot = s[12] + i * size12;
        }
        psfb12[PSFB12] = 192;

        Some(Self { l, s, psfb21, psfb12 })
    }
}

/// Raw `(long_sfb, short_sfb)` boundaries corresponding to LAME's `sfBandIndex[9]`.
pub const SF_BAND_RAW: [([usize; SBMAX_L + 1], [usize; SBMAX_S + 1]); 9] = [
    // 0: 22.05 kHz (MPEG-2)
    (
        [0, 6, 12, 18, 24, 30, 36, 44, 54, 66, 80, 96, 116, 140, 168, 200, 238, 284, 336, 396, 464, 522, 576],
        [0, 4, 8, 12, 18, 24, 32, 42, 56, 74, 100, 132, 174, 192],
    ),
    // 1: 24 kHz (MPEG-2)
    (
        [0, 6, 12, 18, 24, 30, 36, 44, 54, 66, 80, 96, 114, 136, 162, 194, 232, 278, 332, 394, 464, 540, 576],
        [0, 4, 8, 12, 18, 26, 36, 48, 62, 80, 104, 136, 180, 192],
    ),
    // 2: 16 kHz (MPEG-2)
    (
        [0, 6, 12, 18, 24, 30, 36, 44, 54, 66, 80, 96, 116, 140, 168, 200, 238, 284, 336, 396, 464, 522, 576],
        [0, 4, 8, 12, 18, 26, 36, 48, 62, 80, 104, 134, 174, 192],
    ),
    // 3: 44.1 kHz (MPEG-1)
    (
        [0, 4, 8, 12, 16, 20, 24, 30, 36, 44, 52, 62, 74, 90, 110, 134, 162, 196, 238, 288, 342, 418, 576],
        [0, 4, 8, 12, 16, 22, 30, 40, 52, 66, 84, 106, 136, 192],
    ),
    // 4: 48 kHz (MPEG-1)
    (
        [0, 4, 8, 12, 16, 20, 24, 30, 36, 42, 50, 60, 72, 88, 106, 128, 156, 190, 230, 276, 330, 384, 576],
        [0, 4, 8, 12, 16, 22, 28, 38, 50, 64, 80, 100, 126, 192],
    ),
    // 5: 32 kHz (MPEG-1)
    (
        [0, 4, 8, 12, 16, 20, 24, 30, 36, 44, 54, 66, 82, 102, 126, 156, 194, 240, 296, 364, 448, 550, 576],
        [0, 4, 8, 12, 16, 22, 30, 42, 58, 78, 104, 138, 180, 192],
    ),
    // 6: 11.025 kHz (MPEG-2.5)
    (
        [0, 6, 12, 18, 24, 30, 36, 44, 54, 66, 80, 96, 116, 140, 168, 200, 238, 284, 336, 396, 464, 522, 576],
        [0, 4, 8, 12, 18, 26, 36, 48, 62, 80, 104, 134, 174, 192],
    ),
    // 7: 12 kHz (MPEG-2.5)
    (
        [0, 6, 12, 18, 24, 30, 36, 44, 54, 66, 80, 96, 116, 140, 168, 200, 238, 284, 336, 396, 464, 522, 576],
        [0, 4, 8, 12, 18, 26, 36, 48, 62, 80, 104, 134, 174, 192],
    ),
    // 8: 8 kHz (MPEG-2.5)
    (
        [0, 12, 24, 36, 48, 60, 72, 88, 108, 132, 160, 192, 232, 280, 336, 400, 476, 566, 568, 570, 572, 574, 576],
        [0, 8, 16, 24, 36, 52, 72, 96, 124, 160, 162, 164, 166, 192],
    ),
];

/// Returns `(mpeg_version_idx, srate_header_idx)` matching LAME's `SmpFrqIndex` + header coding.
pub const fn sample_rate_indices(sample_rate_hz: u32) -> Option<(usize, u8)> {
    match sample_rate_hz {
        44_100 => Some((1, 0)),
        48_000 => Some((1, 1)),
        32_000 => Some((1, 2)),
        22_050 => Some((0, 0)),
        24_000 => Some((0, 1)),
        16_000 => Some((0, 2)),
        11_025 => Some((2, 0)),
        12_000 => Some((2, 1)),
        8_000 => Some((2, 2)),
        _ => None,
    }
}

/// Maps `(MpegVersion, kbps)` to its 4-bit MPEG Layer III `bitrate_index` (`1..=14`).
pub fn bitrate_index(version: MpegVersion, kbps: u16) -> Option<usize> {
    let ver_idx = match version {
        MpegVersion::Mpeg2 => 0,
        MpegVersion::Mpeg1 => 1,
        MpegVersion::Mpeg2_5 => 2,
    };
    for i in 1..=14 {
        if BITRATE_TABLE[ver_idx][i] == i32::from(kbps) {
            return Some(i);
        }
    }
    None
}

/// Finds the nearest legal Layer III bitrate (in kbps) for `version`.
pub fn nearest_legal_bitrate(version: MpegVersion, target_kbps: u16) -> u16 {
    let ver_idx = match version {
        MpegVersion::Mpeg2 => 0,
        MpegVersion::Mpeg1 => 1,
        MpegVersion::Mpeg2_5 => 2,
    };
    let mut best = BITRATE_TABLE[ver_idx][1];
    for i in 2..=14 {
        let cand = BITRATE_TABLE[ver_idx][i];
        if cand > 0 && (cand - i32::from(target_kbps)).abs() < (best - i32::from(target_kbps)).abs() {
            best = cand;
        }
    }
    best as u16
}

/// Converts frequency in Hz to Zwicker Bark critical-band rate (`util.c:freq2bark`).
#[inline]
pub fn freq2bark(mut freq_hz: f32) -> f32 {
    if freq_hz < 0.0 {
        freq_hz = 0.0;
    }
    let khz = freq_hz * 0.001;
    13.0 * (0.76 * khz).atan() + 3.5 * ((khz * khz) / (7.5 * 7.5)).atan()
}

/// Gabriel Bouvigne's modified Painter & Spanias ATH curve in dB (`util.c:ATHformula_GB`).
pub fn ath_formula_gb(mut freq_hz: f32, value: f32, f_min_khz: f32, f_max_khz: f32) -> f32 {
    if freq_hz < -0.3 {
        freq_hz = 3410.0;
    }
    let mut f = freq_hz * 0.001;
    if f < f_min_khz {
        f = f_min_khz;
    }
    if f > f_max_khz {
        f = f_max_khz;
    }
    3.640 * f.powf(-0.8)
        - 6.800 * (-0.6 * (f - 3.4) * (f - 3.4)).exp()
        + 6.000 * (-0.15 * (f - 8.7) * (f - 8.7)).exp()
        + (0.6 + 0.04 * value) * 0.001 * f.powi(4)
}

/// LAME default `ATHtype = 4` MDCT-domain ATH energy for frequency `freq_hz`.
pub fn ath_mdct(freq_hz: f32, ath_curve: f32, ath_offset_db: f32) -> f32 {
    let ath_db = ath_formula_gb(freq_hz, ath_curve, 0.1, 24.0) - NSATHSCALE + ath_offset_db;
    10.0_f32.powf(ath_db * 0.1)
}

/// Precomputed Absolute Threshold of Hearing (ATH) values per scale-factor band.
#[derive(Debug, Clone)]
pub struct AthTables {
    /// Long-block ATH energy per band (`0..22`).
    pub l: [f32; SBMAX_L],
    /// `sfb21` pseudo-subband ATH energy (`0..6`).
    pub psfb21: [f32; PSFB21],
    /// Short-block ATH energy per band (`0..13`).
    pub s: [f32; SBMAX_S],
    /// Short-block `sfb12` pseudo-subband ATH energy (`0..6`).
    pub psfb12: [f32; PSFB12],
    /// Psychoacoustic CBANDS partition ATH energy (`long`, `short`).
    pub cb_l: [f32; CBANDS],
    /// Short-block CBANDS partition ATH energy.
    pub cb_s: [f32; CBANDS],
    /// Equal-loudness curve over 513 long FFT bins (`eql_w`).
    pub eql_w: [f32; HBLKSIZE],
    /// Minimum ATH floor in dB (`10 * log10(ath_mdct(-1.0))`).
    pub floor_db: f32,
}

impl AthTables {
    /// Computes LAME `compute_ath` per-band ATH floors for `sample_rate_hz`.
    pub fn compute(
        sample_rate_hz: u32,
        sfb: &ScalefacBand,
        ath_curve: f32,
        ath_offset_db: f32,
    ) -> Self {
        let samp_freq = sample_rate_hz as f32;
        let mut l = [0.0_f32; SBMAX_L];
        let mut psfb21 = [0.0_f32; PSFB21];
        let mut s = [0.0_f32; SBMAX_S];
        let mut psfb12 = [0.0_f32; PSFB12];

        for band in 0..SBMAX_L {
            let start = sfb.l[band];
            let end = sfb.l[band + 1];
            let mut min_ath = f32::MAX;
            for i in start..end {
                let freq = (i as f32) * samp_freq / (2.0 * 576.0);
                min_ath = min_ath.min(ath_mdct(freq, ath_curve, ath_offset_db));
            }
            l[band] = min_ath;
        }

        for band in 0..PSFB21 {
            let start = sfb.psfb21[band];
            let end = sfb.psfb21[band + 1];
            let mut min_ath = f32::MAX;
            for i in start..end {
                let freq = (i as f32) * samp_freq / (2.0 * 576.0);
                min_ath = min_ath.min(ath_mdct(freq, ath_curve, ath_offset_db));
            }
            psfb21[band] = min_ath;
        }

        for band in 0..SBMAX_S {
            let start = sfb.s[band];
            let end = sfb.s[band + 1];
            let mut min_ath = f32::MAX;
            for i in start..end {
                let freq = (i as f32) * samp_freq / (2.0 * 192.0);
                min_ath = min_ath.min(ath_mdct(freq, ath_curve, ath_offset_db));
            }
            s[band] = min_ath * ((end - start) as f32);
        }

        let s12_width = (sfb.s[13] - sfb.s[12]) as f32;
        for band in 0..PSFB12 {
            let start = sfb.psfb12[band];
            let end = sfb.psfb12[band + 1];
            let mut min_ath = f32::MAX;
            for i in start..end {
                let freq = (i as f32) * samp_freq / (2.0 * 192.0);
                min_ath = min_ath.min(ath_mdct(freq, ath_curve, ath_offset_db));
            }
            psfb12[band] = min_ath * s12_width;
        }

        let ath_min_db = ath_formula_gb(-1.0, ath_curve, 0.1, 24.0);
        let mut eql_w = [0.0_f32; HBLKSIZE];
        for (i, slot) in eql_w.iter_mut().enumerate() {
            let freq = samp_freq * (i as f32) / (BLKSIZE as f32);
            let db = ath_min_db - ath_formula_gb(freq, ath_curve, 0.1, 24.0);
            *slot = 10.0_f32.powf(db * 0.1);
        }

        let floor_db = 10.0 * ath_mdct(-1.0, ath_curve, ath_offset_db).log10();

        Self {
            l,
            psfb21,
            s,
            psfb12,
            cb_l: [0.0; CBANDS],
            cb_s: [0.0; CBANDS],
            eql_w,
            floor_db,
        }
    }
}

/// Precalculated quantization power lookup tables (`pow43`, `adj43`, `pow20`, `ipow20`, band factors).
#[derive(Debug, Clone)]
pub struct QuantTables {
    /// `i^(4/3)` for `0..PRECALC_SIZE`.
    pub pow43: Vec<f32>,
    /// Takehiro non-uniform rounding offsets `adj43[0..PRECALC_SIZE]`.
    pub adj43: Vec<f32>,
    /// `2^((i - 210 - Q_MAX2) * 0.25)` dequantizer gain steps.
    pub pow20: [f32; Q_MAX + Q_MAX2 + 1],
    /// `2^((i - 210) * -0.1875)` inverse quantizer steps (`(|xr|^(3/4))` domain).
    pub ipow20: [f32; Q_MAX],
    /// LAME `nspsytune` / `vbr-new` long-block masking payload adjustments.
    pub longfact: [f32; SBMAX_L],
    /// LAME `nspsytune` / `vbr-new` short-block masking payload adjustments.
    pub shortfact: [f32; SBMAX_S],
}

impl QuantTables {
    /// Precalculates all LAME `iteration_init` lookup tables once per encoder instance.
    pub fn new() -> Self {
        let mut pow43 = vec![0.0_f32; PRECALC_SIZE];
        for (i, slot) in pow43.iter_mut().enumerate().skip(1) {
            *slot = (i as f64).powf(4.0 / 3.0) as f32;
        }

        let mut adj43 = vec![0.0_f32; PRECALC_SIZE];
        for i in 0..(PRECALC_SIZE - 1) {
            let mid = 0.5 * (f64::from(pow43[i]) + f64::from(pow43[i + 1]));
            adj43[i] = ((i + 1) as f64 - mid.powf(0.75)) as f32;
        }
        adj43[PRECALC_SIZE - 1] = 0.5;

        let mut ipow20 = [0.0_f32; Q_MAX];
        for (i, slot) in ipow20.iter_mut().enumerate() {
            *slot = 2.0_f64.powf(((i as i32 - 210) as f64) * -0.1875) as f32;
        }

        let mut pow20 = [0.0_f32; Q_MAX + Q_MAX2 + 1];
        for (i, slot) in pow20.iter_mut().enumerate() {
            *slot = 2.0_f64.powf(((i as i32 - 210 - Q_MAX2 as i32) as f64) * 0.25) as f32;
        }

        // LAME `payload_long[1]` = [-0.500, -0.250, -0.025, +0.500]
        let mut longfact = [1.0_f32; SBMAX_L];
        let lf0 = 10.0_f32.powf(-0.500 * 0.1);
        let lf1 = 10.0_f32.powf(-0.250 * 0.1);
        let lf2 = 10.0_f32.powf(-0.025 * 0.1);
        let lf3 = 10.0_f32.powf(0.500 * 0.1);
        for slot in &mut longfact[0..=6] {
            *slot = lf0;
        }
        for slot in &mut longfact[7..=13] {
            *slot = lf1;
        }
        for slot in &mut longfact[14..=20] {
            *slot = lf2;
        }
        longfact[21] = lf3;

        // LAME `payload_short[1]` = [-2.000, -1.000, -0.050, +0.500]
        let mut shortfact = [1.0_f32; SBMAX_S];
        let sf0 = 10.0_f32.powf(-2.000 * 0.1);
        let sf1 = 10.0_f32.powf(-1.000 * 0.1);
        let sf2 = 10.0_f32.powf(-0.050 * 0.1);
        let sf3 = 10.0_f32.powf(0.500 * 0.1);
        for slot in &mut shortfact[0..=2] {
            *slot = sf0;
        }
        for slot in &mut shortfact[3..=6] {
            *slot = sf1;
        }
        for slot in &mut shortfact[7..=11] {
            *slot = sf2;
        }
        shortfact[12] = sf3;

        Self {
            pow43,
            adj43,
            pow20,
            ipow20,
            longfact,
            shortfact,
        }
    }
}

impl Default for QuantTables {
    fn default() -> Self {
        Self::new()
    }
}

/// One ISO/IEC 11172-3 Huffman codebook entry (`tables.h:struct huffcodetab`).
#[derive(Debug, Clone, Copy)]
pub struct HuffCodeTab {
    /// Table dimension (`xlen x xlen` for pair tables; `linbits` count for escape tables `16..=31`).
    pub xlen: u16,
    /// Maximum `linbits` escape value (`0` for non-escape tables `0..=15`).
    pub linmax: u16,
    /// Huffman codewords (`x * xlen + y` for `0..=15`, `x * 16 + y` for `16..=31`, or 16 quad entries for `32..=33`).
    pub table: &'static [u16],
    /// Huffman codeword bit lengths.
    pub hlen: &'static [u8],
}

const T1_HB: [u16; 4] = [1, 1, 1, 0];
const T2_HB: [u16; 9] = [1, 2, 1, 3, 1, 1, 3, 2, 0];
const T3_HB: [u16; 9] = [3, 2, 1, 1, 1, 1, 3, 2, 0];
const T5_HB: [u16; 16] = [1, 2, 6, 5, 3, 1, 4, 4, 7, 5, 7, 1, 6, 1, 1, 0];
const T6_HB: [u16; 16] = [7, 3, 5, 1, 6, 2, 3, 2, 5, 4, 4, 1, 3, 3, 2, 0];
const T7_HB: [u16; 36] = [
    1, 2, 10, 19, 16, 10,
    3, 3, 7, 10, 5, 3,
    11, 4, 13, 17, 8, 4,
    12, 11, 18, 15, 11, 2,
    7, 6, 9, 14, 3, 1,
    6, 4, 5, 3, 2, 0,
];
const T8_HB: [u16; 36] = [
    3, 4, 6, 18, 12, 5,
    5, 1, 2, 16, 9, 3,
    7, 3, 5, 14, 7, 3,
    19, 17, 15, 13, 10, 4,
    13, 5, 8, 11, 5, 1,
    12, 4, 4, 1, 1, 0,
];
const T9_HB: [u16; 36] = [
    7, 5, 9, 14, 15, 7,
    6, 4, 5, 5, 6, 7,
    7, 6, 8, 8, 8, 5,
    15, 6, 9, 10, 5, 1,
    11, 7, 9, 6, 4, 1,
    14, 4, 6, 2, 6, 0,
];
const T10_HB: [u16; 64] = [
    1, 2, 10, 23, 35, 30, 12, 17,
    3, 3, 8, 12, 18, 21, 12, 7,
    11, 9, 15, 21, 32, 40, 19, 6,
    14, 13, 22, 34, 46, 23, 18, 7,
    20, 19, 33, 47, 27, 22, 9, 3,
    31, 22, 41, 26, 21, 20, 5, 3,
    14, 13, 10, 11, 16, 6, 5, 1,
    9, 8, 7, 8, 4, 4, 2, 0,
];
const T11_HB: [u16; 64] = [
    3, 4, 10, 24, 34, 33, 21, 15,
    5, 3, 4, 10, 32, 17, 11, 10,
    11, 7, 13, 18, 30, 31, 20, 5,
    25, 11, 19, 59, 27, 18, 12, 5,
    35, 33, 31, 58, 30, 16, 7, 5,
    28, 26, 32, 19, 17, 15, 8, 14,
    14, 12, 9, 13, 14, 9, 4, 1,
    11, 4, 6, 6, 6, 3, 2, 0,
];
const T12_HB: [u16; 64] = [
    9, 6, 16, 33, 41, 39, 38, 26,
    7, 5, 6, 9, 23, 16, 26, 11,
    17, 7, 11, 14, 21, 30, 10, 7,
    17, 10, 15, 12, 18, 28, 14, 5,
    32, 13, 22, 19, 18, 16, 9, 5,
    40, 17, 31, 29, 17, 13, 4, 2,
    27, 12, 11, 15, 10, 7, 4, 1,
    27, 12, 8, 12, 6, 3, 1, 0,
];
const T13_HB: [u16; 256] = [
    1, 5, 14, 21, 34, 51, 46, 71, 42, 52, 68, 52, 67, 44, 43, 19,
    3, 4, 12, 19, 31, 26, 44, 33, 31, 24, 32, 24, 31, 35, 22, 14,
    15, 13, 23, 36, 59, 49, 77, 65, 29, 40, 30, 40, 27, 33, 42, 16,
    22, 20, 37, 61, 56, 79, 73, 64, 43, 76, 56, 37, 26, 31, 25, 14,
    35, 16, 60, 57, 97, 75, 114, 91, 54, 73, 55, 41, 48, 53, 23, 24,
    58, 27, 50, 96, 76, 70, 93, 84, 77, 58, 79, 29, 74, 49, 41, 17,
    47, 45, 78, 74, 115, 94, 90, 79, 69, 83, 71, 50, 59, 38, 36, 15,
    72, 34, 56, 95, 92, 85, 91, 90, 86, 73, 77, 65, 51, 44, 43, 42,
    43, 20, 30, 44, 55, 78, 72, 87, 78, 61, 46, 54, 37, 30, 20, 16,
    53, 25, 41, 37, 44, 59, 54, 81, 66, 76, 57, 54, 37, 18, 39, 11,
    35, 33, 31, 57, 42, 82, 72, 80, 47, 58, 55, 21, 22, 26, 38, 22,
    53, 25, 23, 38, 70, 60, 51, 36, 55, 26, 34, 23, 27, 14, 9, 7,
    34, 32, 28, 39, 49, 75, 30, 52, 48, 40, 52, 28, 18, 17, 9, 5,
    45, 21, 34, 64, 56, 50, 49, 45, 31, 19, 12, 15, 10, 7, 6, 3,
    48, 23, 20, 39, 36, 35, 53, 21, 16, 23, 13, 10, 6, 1, 4, 2,
    16, 15, 17, 27, 25, 20, 29, 11, 17, 12, 16, 8, 1, 1, 0, 1,
];
const T15_HB: [u16; 256] = [
    7, 12, 18, 53, 47, 76, 124, 108, 89, 123, 108, 119, 107, 81, 122, 63,
    13, 5, 16, 27, 46, 36, 61, 51, 42, 70, 52, 83, 65, 41, 59, 36,
    19, 17, 15, 24, 41, 34, 59, 48, 40, 64, 50, 78, 62, 80, 56, 33,
    29, 28, 25, 43, 39, 63, 55, 93, 76, 59, 93, 72, 54, 75, 50, 29,
    52, 22, 42, 40, 67, 57, 95, 79, 72, 57, 89, 69, 49, 66, 46, 27,
    77, 37, 35, 66, 58, 52, 91, 74, 62, 48, 79, 63, 90, 62, 40, 38,
    125, 32, 60, 56, 50, 92, 78, 65, 55, 87, 71, 51, 73, 51, 70, 30,
    109, 53, 49, 94, 88, 75, 66, 122, 91, 73, 56, 42, 64, 44, 21, 25,
    90, 43, 41, 77, 73, 63, 56, 92, 77, 66, 47, 67, 48, 53, 36, 20,
    71, 34, 67, 60, 58, 49, 88, 76, 67, 106, 71, 54, 38, 39, 23, 15,
    109, 53, 51, 47, 90, 82, 58, 57, 48, 72, 57, 41, 23, 27, 62, 9,
    86, 42, 40, 37, 70, 64, 52, 43, 70, 55, 42, 25, 29, 18, 11, 11,
    118, 68, 30, 55, 50, 46, 74, 65, 49, 39, 24, 16, 22, 13, 14, 7,
    91, 44, 39, 38, 34, 63, 52, 45, 31, 52, 28, 19, 14, 8, 9, 3,
    123, 60, 58, 53, 47, 43, 32, 22, 37, 24, 17, 12, 15, 10, 2, 1,
    71, 37, 34, 30, 28, 20, 17, 26, 21, 16, 10, 6, 8, 6, 2, 0,
];
const T16_HB: [u16; 256] = [
    1, 5, 14, 44, 74, 63, 110, 93, 172, 149, 138, 242, 225, 195, 376, 17,
    3, 4, 12, 20, 35, 62, 53, 47, 83, 75, 68, 119, 201, 107, 207, 9,
    15, 13, 23, 38, 67, 58, 103, 90, 161, 72, 127, 117, 110, 209, 206, 16,
    45, 21, 39, 69, 64, 114, 99, 87, 158, 140, 252, 212, 199, 387, 365, 26,
    75, 36, 68, 65, 115, 101, 179, 164, 155, 264, 246, 226, 395, 382, 362, 9,
    66, 30, 59, 56, 102, 185, 173, 265, 142, 253, 232, 400, 388, 378, 445, 16,
    111, 54, 52, 100, 184, 178, 160, 133, 257, 244, 228, 217, 385, 366, 715, 10,
    98, 48, 91, 88, 165, 157, 148, 261, 248, 407, 397, 372, 380, 889, 884, 8,
    85, 84, 81, 159, 156, 143, 260, 249, 427, 401, 392, 383, 727, 713, 708, 7,
    154, 76, 73, 141, 131, 256, 245, 426, 406, 394, 384, 735, 359, 710, 352, 11,
    139, 129, 67, 125, 247, 233, 229, 219, 393, 743, 737, 720, 885, 882, 439, 4,
    243, 120, 118, 115, 227, 223, 396, 746, 742, 736, 721, 712, 706, 223, 436, 6,
    202, 224, 222, 218, 216, 389, 386, 381, 364, 888, 443, 707, 440, 437, 1728, 4,
    747, 211, 210, 208, 370, 379, 734, 723, 714, 1735, 883, 877, 876, 3459, 865, 2,
    377, 369, 102, 187, 726, 722, 358, 711, 709, 866, 1734, 871, 3458, 870, 434, 0,
    12, 10, 7, 11, 10, 17, 11, 9, 13, 12, 10, 7, 5, 3, 1, 3,
];
const T24_HB: [u16; 256] = [
    15, 13, 46, 80, 146, 262, 248, 434, 426, 669, 653, 649, 621, 517, 1032, 88,
    14, 12, 21, 38, 71, 130, 122, 216, 209, 198, 327, 345, 319, 297, 279, 42,
    47, 22, 41, 74, 68, 128, 120, 221, 207, 194, 182, 340, 315, 295, 541, 18,
    81, 39, 75, 70, 134, 125, 116, 220, 204, 190, 178, 325, 311, 293, 271, 16,
    147, 72, 69, 135, 127, 118, 112, 210, 200, 188, 352, 323, 306, 285, 540, 14,
    263, 66, 129, 126, 119, 114, 214, 202, 192, 180, 341, 317, 301, 281, 262, 12,
    249, 123, 121, 117, 113, 215, 206, 195, 185, 347, 330, 308, 291, 272, 520, 10,
    435, 115, 111, 109, 211, 203, 196, 187, 353, 332, 313, 298, 283, 531, 381, 17,
    427, 212, 208, 205, 201, 193, 186, 177, 169, 320, 303, 286, 268, 514, 377, 16,
    335, 199, 197, 191, 189, 181, 174, 333, 321, 305, 289, 275, 521, 379, 371, 11,
    668, 184, 183, 179, 175, 344, 331, 314, 304, 290, 277, 530, 383, 373, 366, 10,
    652, 346, 171, 168, 164, 318, 309, 299, 287, 276, 263, 513, 375, 368, 362, 6,
    648, 322, 316, 312, 307, 302, 292, 284, 269, 261, 512, 376, 370, 364, 359, 4,
    620, 300, 296, 294, 288, 282, 273, 266, 515, 380, 374, 369, 365, 361, 357, 2,
    1033, 280, 278, 274, 267, 264, 259, 382, 378, 372, 367, 363, 360, 358, 356, 0,
    43, 20, 19, 17, 15, 13, 11, 9, 7, 6, 4, 7, 5, 3, 1, 3,
];
const T32_HB: [u16; 16] = [
    1 << 0, 5 << 1, 4 << 1, 5 << 2, 6 << 1, 5 << 2, 4 << 2, 4 << 3,
    7 << 1, 3 << 2, 6 << 2, 0 << 3, 7 << 2, 2 << 3, 3 << 3, 1 << 4,
];
const T33_HB: [u16; 16] = [
    15 << 0, 14 << 1, 13 << 1, 12 << 2, 11 << 1, 10 << 2, 9 << 2, 8 << 3,
    7 << 1, 6 << 2, 5 << 2, 4 << 3, 3 << 2, 2 << 3, 1 << 3, 0 << 4,
];

const T1_L: [u8; 4] = [1, 4, 3, 5];
const T2_L: [u8; 9] = [1, 4, 7, 4, 5, 7, 6, 7, 8];
const T3_L: [u8; 9] = [2, 3, 7, 4, 4, 7, 6, 7, 8];
const T5_L: [u8; 16] = [1, 4, 7, 8, 4, 5, 8, 9, 7, 8, 9, 10, 8, 8, 9, 10];
const T6_L: [u8; 16] = [3, 4, 6, 8, 4, 4, 6, 7, 5, 6, 7, 8, 7, 7, 8, 9];
const T7_L: [u8; 36] = [
    1, 4, 7, 9, 9, 10,
    4, 6, 8, 9, 9, 10,
    7, 7, 9, 10, 10, 11,
    8, 9, 10, 11, 11, 11,
    8, 9, 10, 11, 11, 12,
    9, 10, 11, 12, 12, 12,
];
const T8_L: [u8; 36] = [
    2, 4, 7, 9, 9, 10,
    4, 4, 6, 10, 10, 10,
    7, 6, 8, 10, 10, 11,
    9, 10, 10, 11, 11, 12,
    9, 9, 10, 11, 12, 12,
    10, 10, 11, 11, 13, 13,
];
const T9_L: [u8; 36] = [
    3, 4, 6, 7, 9, 10,
    4, 5, 6, 7, 8, 10,
    5, 6, 7, 8, 9, 10,
    7, 7, 8, 9, 9, 10,
    8, 8, 9, 9, 10, 11,
    9, 9, 10, 10, 11, 11,
];
const T10_L: [u8; 64] = [
    1, 4, 7, 9, 10, 10, 10, 11,
    4, 6, 8, 9, 10, 11, 10, 10,
    7, 8, 9, 10, 11, 12, 11, 11,
    8, 9, 10, 11, 12, 12, 11, 12,
    9, 10, 11, 12, 12, 12, 12, 12,
    10, 11, 12, 12, 13, 13, 12, 13,
    9, 10, 11, 12, 12, 12, 13, 13,
    10, 10, 11, 12, 12, 13, 13, 13,
];
const T11_L: [u8; 64] = [
    2, 4, 6, 8, 9, 10, 9, 10,
    4, 5, 6, 8, 10, 10, 9, 10,
    6, 7, 8, 9, 10, 11, 10, 10,
    8, 8, 9, 11, 10, 12, 10, 11,
    9, 10, 10, 11, 11, 12, 11, 12,
    9, 10, 11, 12, 12, 13, 12, 13,
    9, 9, 9, 10, 11, 12, 12, 12,
    9, 9, 10, 11, 12, 12, 12, 12,
];
const T12_L: [u8; 64] = [
    4, 4, 6, 8, 9, 10, 10, 10,
    4, 5, 6, 7, 9, 9, 10, 10,
    6, 6, 7, 8, 9, 10, 9, 10,
    7, 7, 8, 8, 9, 10, 10, 10,
    8, 8, 9, 9, 10, 10, 10, 11,
    9, 9, 10, 10, 10, 11, 10, 11,
    9, 9, 9, 10, 10, 11, 11, 12,
    10, 10, 10, 11, 11, 11, 11, 12,
];
const T13_L: [u8; 256] = [
    1, 5, 7, 8, 9, 10, 10, 11, 10, 11, 12, 12, 13, 13, 14, 14,
    4, 6, 8, 9, 10, 10, 11, 11, 11, 11, 12, 12, 13, 14, 14, 14,
    7, 8, 9, 10, 11, 11, 12, 12, 11, 12, 12, 13, 13, 14, 15, 15,
    8, 9, 10, 11, 11, 12, 12, 12, 12, 13, 13, 13, 13, 14, 15, 15,
    9, 9, 11, 11, 12, 12, 13, 13, 12, 13, 13, 14, 14, 15, 15, 16,
    10, 10, 11, 12, 12, 12, 13, 13, 13, 13, 14, 13, 15, 15, 16, 16,
    10, 11, 12, 12, 13, 13, 13, 13, 13, 14, 14, 14, 15, 15, 16, 16,
    11, 11, 12, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 16, 18, 18,
    10, 10, 11, 12, 12, 13, 13, 14, 14, 14, 14, 15, 15, 16, 17, 17,
    11, 11, 12, 12, 13, 13, 13, 15, 14, 15, 15, 16, 16, 16, 18, 17,
    11, 12, 12, 13, 13, 14, 14, 15, 14, 15, 16, 15, 16, 17, 18, 19,
    12, 12, 12, 13, 14, 14, 14, 14, 15, 15, 15, 16, 17, 17, 17, 18,
    12, 13, 13, 14, 14, 15, 14, 15, 16, 16, 17, 17, 17, 18, 18, 18,
    13, 13, 14, 15, 15, 15, 16, 16, 16, 16, 16, 17, 18, 17, 18, 18,
    14, 14, 14, 15, 15, 15, 17, 16, 16, 19, 17, 17, 17, 19, 18, 18,
    13, 14, 15, 16, 16, 16, 17, 16, 17, 17, 18, 18, 21, 20, 21, 18,
];
const T15_L: [u8; 256] = [
    3, 5, 6, 8, 8, 9, 10, 10, 10, 11, 11, 12, 12, 12, 13, 14,
    5, 5, 7, 8, 9, 9, 10, 10, 10, 11, 11, 12, 12, 12, 13, 13,
    6, 7, 7, 8, 9, 9, 10, 10, 10, 11, 11, 12, 12, 13, 13, 13,
    7, 8, 8, 9, 9, 10, 10, 11, 11, 11, 12, 12, 12, 13, 13, 13,
    8, 8, 9, 9, 10, 10, 11, 11, 11, 11, 12, 12, 12, 13, 13, 13,
    9, 9, 9, 10, 10, 10, 11, 11, 11, 11, 12, 12, 13, 13, 13, 14,
    10, 9, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 13, 13, 14, 14,
    10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 13, 14,
    10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 14, 14, 14,
    10, 10, 11, 11, 11, 11, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14,
    11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 13, 13, 14, 15, 14,
    11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 15,
    12, 12, 11, 12, 12, 12, 13, 13, 13, 13, 13, 13, 14, 14, 15, 15,
    12, 12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 14, 15, 15,
    13, 13, 13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 14, 15,
    13, 13, 13, 13, 13, 13, 13, 14, 14, 14, 14, 14, 15, 15, 15, 15,
];
const T16_5_L: [u8; 256] = [
    1, 5, 7, 9, 10, 10, 11, 11, 12, 12, 12, 13, 13, 13, 14, 11,
    4, 6, 8, 9, 10, 11, 11, 11, 12, 12, 12, 13, 14, 13, 14, 11,
    7, 8, 9, 10, 11, 11, 12, 12, 13, 12, 13, 13, 13, 14, 14, 12,
    9, 9, 10, 11, 11, 12, 12, 12, 13, 13, 14, 14, 14, 15, 15, 13,
    10, 10, 11, 11, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 12,
    10, 10, 11, 11, 12, 13, 13, 14, 13, 14, 14, 15, 15, 15, 16, 13,
    11, 11, 11, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 16, 13,
    11, 11, 12, 12, 13, 13, 13, 14, 14, 15, 15, 15, 15, 17, 17, 13,
    11, 12, 12, 13, 13, 13, 14, 14, 15, 15, 15, 15, 16, 16, 16, 13,
    12, 12, 12, 13, 13, 14, 14, 15, 15, 15, 15, 16, 15, 16, 15, 14,
    12, 13, 12, 13, 14, 14, 14, 14, 15, 16, 16, 16, 17, 17, 16, 13,
    13, 13, 13, 13, 14, 14, 15, 16, 16, 16, 16, 16, 16, 15, 16, 14,
    13, 14, 14, 14, 14, 15, 15, 15, 15, 17, 16, 16, 16, 16, 18, 14,
    15, 14, 14, 14, 15, 15, 16, 16, 16, 18, 17, 17, 17, 19, 17, 14,
    14, 15, 13, 14, 16, 16, 15, 16, 16, 17, 18, 17, 19, 17, 16, 14,
    11, 11, 11, 12, 12, 13, 13, 13, 14, 14, 14, 14, 14, 14, 14, 12,
];
const T16_L: [u8; 256] = [
    1, 5, 7, 9, 10, 10, 11, 11, 12, 12, 12, 13, 13, 13, 14, 10,
    4, 6, 8, 9, 10, 11, 11, 11, 12, 12, 12, 13, 14, 13, 14, 10,
    7, 8, 9, 10, 11, 11, 12, 12, 13, 12, 13, 13, 13, 14, 14, 11,
    9, 9, 10, 11, 11, 12, 12, 12, 13, 13, 14, 14, 14, 15, 15, 12,
    10, 10, 11, 11, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 11,
    10, 10, 11, 11, 12, 13, 13, 14, 13, 14, 14, 15, 15, 15, 16, 12,
    11, 11, 11, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 16, 12,
    11, 11, 12, 12, 13, 13, 13, 14, 14, 15, 15, 15, 15, 17, 17, 12,
    11, 12, 12, 13, 13, 13, 14, 14, 15, 15, 15, 15, 16, 16, 16, 12,
    12, 12, 12, 13, 13, 14, 14, 15, 15, 15, 15, 16, 15, 16, 15, 13,
    12, 13, 12, 13, 14, 14, 14, 14, 15, 16, 16, 16, 17, 17, 16, 12,
    13, 13, 13, 13, 14, 14, 15, 16, 16, 16, 16, 16, 16, 15, 16, 13,
    13, 14, 14, 14, 14, 15, 15, 15, 15, 17, 16, 16, 16, 16, 18, 13,
    15, 14, 14, 14, 15, 15, 16, 16, 16, 18, 17, 17, 17, 19, 17, 13,
    14, 15, 13, 14, 16, 16, 15, 16, 16, 17, 18, 17, 19, 17, 16, 13,
    10, 10, 10, 11, 11, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 10,
];
const T24_L: [u8; 256] = [
    4, 5, 7, 8, 9, 10, 10, 11, 11, 12, 12, 12, 12, 12, 13, 10,
    5, 6, 7, 8, 9, 10, 10, 11, 11, 11, 12, 12, 12, 12, 12, 10,
    7, 7, 8, 9, 9, 10, 10, 11, 11, 11, 11, 12, 12, 12, 13, 9,
    8, 8, 9, 9, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 9,
    9, 9, 9, 10, 10, 10, 10, 11, 11, 11, 12, 12, 12, 12, 13, 9,
    10, 9, 10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 9,
    10, 10, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 9,
    11, 10, 10, 10, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 10,
    11, 11, 11, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 13, 13, 10,
    11, 11, 11, 11, 11, 11, 11, 12, 12, 12, 12, 12, 13, 13, 13, 10,
    12, 11, 11, 11, 11, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 10,
    12, 12, 11, 11, 11, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 10,
    12, 12, 12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 10,
    12, 12, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 10,
    13, 12, 12, 12, 12, 12, 12, 13, 13, 13, 13, 13, 13, 13, 13, 10,
    9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 9, 10, 10, 10, 10, 6,
];

/// `count1` quad table A bit lengths (`ht[32].hlen`, including sign bits).
pub const T32_L: [u8; 16] = [
    1, 5, 5, 7, 5, 8, 7, 9,
    5, 7, 7, 9, 7, 9, 9, 10,
];
/// `count1` quad table B bit lengths (`ht[33].hlen`, including sign bits).
pub const T33_L: [u8; 16] = [
    4, 5, 5, 6, 5, 6, 6, 7,
    5, 6, 6, 7, 6, 7, 7, 8,
];

/// Packed `(ht[16].hlen[i] << 16) + ht[24].hlen[i]` fast pair bit-counting table (`takehiro.c`).
pub const LARGETBL: [u32; 256] = [
    0x010004, 0x050005, 0x070007, 0x090008, 0x0a0009, 0x0a000a, 0x0b000a, 0x0b000b,
    0x0c000b, 0x0c000c, 0x0c000c, 0x0d000c, 0x0d000c, 0x0d000c, 0x0e000d, 0x0a000a,
    0x040005, 0x060006, 0x080007, 0x090008, 0x0a0009, 0x0b000a, 0x0b000a, 0x0b000b,
    0x0c000b, 0x0c000b, 0x0c000c, 0x0d000c, 0x0e000c, 0x0d000c, 0x0e000c, 0x0a000a,
    0x070007, 0x080007, 0x090008, 0x0a0009, 0x0b0009, 0x0b000a, 0x0c000a, 0x0c000b,
    0x0d000b, 0x0c000b, 0x0d000b, 0x0d000c, 0x0d000c, 0x0e000c, 0x0e000d, 0x0b0009,
    0x090008, 0x090008, 0x0a0009, 0x0b0009, 0x0b000a, 0x0c000a, 0x0c000a, 0x0c000b,
    0x0d000b, 0x0d000b, 0x0e000b, 0x0e000c, 0x0e000c, 0x0f000c, 0x0f000c, 0x0c0009,
    0x0a0009, 0x0a0009, 0x0b0009, 0x0b000a, 0x0c000a, 0x0c000a, 0x0d000a, 0x0d000b,
    0x0d000b, 0x0e000b, 0x0e000c, 0x0e000c, 0x0f000c, 0x0f000c, 0x0f000d, 0x0b0009,
    0x0a000a, 0x0a0009, 0x0b000a, 0x0b000a, 0x0c000a, 0x0d000a, 0x0d000b, 0x0e000b,
    0x0d000b, 0x0e000b, 0x0e000c, 0x0f000c, 0x0f000c, 0x0f000c, 0x10000c, 0x0c0009,
    0x0b000a, 0x0b000a, 0x0b000a, 0x0c000a, 0x0d000a, 0x0d000b, 0x0d000b, 0x0d000b,
    0x0e000b, 0x0e000c, 0x0e000c, 0x0e000c, 0x0f000c, 0x0f000c, 0x10000d, 0x0c0009,
    0x0b000b, 0x0b000a, 0x0c000a, 0x0c000a, 0x0d000b, 0x0d000b, 0x0d000b, 0x0e000b,
    0x0e000c, 0x0f000c, 0x0f000c, 0x0f000c, 0x0f000c, 0x11000d, 0x11000d, 0x0c000a,
    0x0b000b, 0x0c000b, 0x0c000b, 0x0d000b, 0x0d000b, 0x0d000b, 0x0e000b, 0x0e000b,
    0x0f000b, 0x0f000c, 0x0f000c, 0x0f000c, 0x10000c, 0x10000d, 0x10000d, 0x0c000a,
    0x0c000b, 0x0c000b, 0x0c000b, 0x0d000b, 0x0d000b, 0x0e000b, 0x0e000b, 0x0f000c,
    0x0f000c, 0x0f000c, 0x0f000c, 0x10000c, 0x0f000d, 0x10000d, 0x0f000d, 0x0d000a,
    0x0c000c, 0x0d000b, 0x0c000b, 0x0d000b, 0x0e000b, 0x0e000c, 0x0e000c, 0x0e000c,
    0x0f000c, 0x10000c, 0x10000c, 0x10000d, 0x11000d, 0x11000d, 0x10000d, 0x0c000a,
    0x0d000c, 0x0d000c, 0x0d000b, 0x0d000b, 0x0e000b, 0x0e000c, 0x0f000c, 0x10000c,
    0x10000c, 0x10000c, 0x10000c, 0x10000d, 0x10000d, 0x0f000d, 0x10000d, 0x0d000a,
    0x0d000c, 0x0e000c, 0x0e000c, 0x0e000c, 0x0e000c, 0x0f000c, 0x0f000c, 0x0f000c,
    0x0f000c, 0x11000c, 0x10000d, 0x10000d, 0x10000d, 0x10000d, 0x12000d, 0x0d000a,
    0x0f000c, 0x0e000c, 0x0e000c, 0x0e000c, 0x0f000c, 0x0f000c, 0x10000c, 0x10000c,
    0x10000d, 0x12000d, 0x11000d, 0x11000d, 0x11000d, 0x13000d, 0x11000d, 0x0d000a,
    0x0e000d, 0x0f000c, 0x0d000c, 0x0e000c, 0x10000c, 0x10000c, 0x0f000c, 0x10000d,
    0x10000d, 0x11000d, 0x12000d, 0x11000d, 0x13000d, 0x11000d, 0x10000d, 0x0d000a,
    0x0a0009, 0x0a0009, 0x0a0009, 0x0b0009, 0x0b0009, 0x0c0009, 0x0c0009, 0x0c0009,
    0x0d0009, 0x0d0009, 0x0d0009, 0x0d000a, 0x0d000a, 0x0d000a, 0x0d000a, 0x0a0006,
];

/// Packed `(ht[2].hlen[i] << 16) + ht[3].hlen[i]` fast pair bit-counting table.
pub const TABLE23: [u32; 9] = [
    0x010002, 0x040003, 0x070007,
    0x040004, 0x050004, 0x070007,
    0x060006, 0x070007, 0x080008,
];

/// Packed `(ht[5].hlen[i] << 16) + ht[6].hlen[i]` fast pair bit-counting table.
pub const TABLE56: [u32; 16] = [
    0x010003, 0x040004, 0x070006, 0x080008,
    0x040004, 0x050004, 0x080006, 0x090007,
    0x070005, 0x080006, 0x090007, 0x0a0008,
    0x080007, 0x080007, 0x090008, 0x0a0009,
];

/// Complete ISO/IEC 11172-3 Layer III Huffman codebook array (`ht[0..34]`).
pub const HT: [HuffCodeTab; HTN] = [
    HuffCodeTab { xlen: 0, linmax: 0, table: &[], hlen: &[] },
    HuffCodeTab { xlen: 2, linmax: 0, table: &T1_HB, hlen: &T1_L },
    HuffCodeTab { xlen: 3, linmax: 0, table: &T2_HB, hlen: &T2_L },
    HuffCodeTab { xlen: 3, linmax: 0, table: &T3_HB, hlen: &T3_L },
    HuffCodeTab { xlen: 0, linmax: 0, table: &[], hlen: &[] },
    HuffCodeTab { xlen: 4, linmax: 0, table: &T5_HB, hlen: &T5_L },
    HuffCodeTab { xlen: 4, linmax: 0, table: &T6_HB, hlen: &T6_L },
    HuffCodeTab { xlen: 6, linmax: 0, table: &T7_HB, hlen: &T7_L },
    HuffCodeTab { xlen: 6, linmax: 0, table: &T8_HB, hlen: &T8_L },
    HuffCodeTab { xlen: 6, linmax: 0, table: &T9_HB, hlen: &T9_L },
    HuffCodeTab { xlen: 8, linmax: 0, table: &T10_HB, hlen: &T10_L },
    HuffCodeTab { xlen: 8, linmax: 0, table: &T11_HB, hlen: &T11_L },
    HuffCodeTab { xlen: 8, linmax: 0, table: &T12_HB, hlen: &T12_L },
    HuffCodeTab { xlen: 16, linmax: 0, table: &T13_HB, hlen: &T13_L },
    HuffCodeTab { xlen: 0, linmax: 0, table: &[], hlen: &T16_5_L },
    HuffCodeTab { xlen: 16, linmax: 0, table: &T15_HB, hlen: &T15_L },
    HuffCodeTab { xlen: 1, linmax: 1, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 2, linmax: 3, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 3, linmax: 7, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 4, linmax: 15, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 6, linmax: 63, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 8, linmax: 255, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 10, linmax: 1023, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 13, linmax: 8191, table: &T16_HB, hlen: &T16_L },
    HuffCodeTab { xlen: 4, linmax: 15, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 5, linmax: 31, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 6, linmax: 63, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 7, linmax: 127, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 8, linmax: 255, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 9, linmax: 511, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 11, linmax: 2047, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 13, linmax: 8191, table: &T24_HB, hlen: &T24_L },
    HuffCodeTab { xlen: 0, linmax: 0, table: &T32_HB, hlen: &T32_L },
    HuffCodeTab { xlen: 0, linmax: 0, table: &T33_HB, hlen: &T33_L },
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn huffman_packed_tables_match_codebook_lengths_bit_for_bit() {
        for i in 0..256 {
            let expected = (u32::from(HT[16].hlen[i]) << 16) + u32::from(HT[24].hlen[i]);
            assert_eq!(LARGETBL[i], expected, "LARGETBL mismatch at {i}");
        }
        for i in 0..9 {
            let expected = (u32::from(HT[2].hlen[i]) << 16) + u32::from(HT[3].hlen[i]);
            assert_eq!(TABLE23[i], expected, "TABLE23 mismatch at {i}");
        }
        for i in 0..16 {
            let expected = (u32::from(HT[5].hlen[i]) << 16) + u32::from(HT[6].hlen[i]);
            assert_eq!(TABLE56[i], expected, "TABLE56 mismatch at {i}");
        }
    }

    #[test]
    fn scalefac_band_tables_cover_exact_576_long_and_192_short_lines() {
        for &sr in &[8_000, 11_025, 12_000, 16_000, 22_050, 24_000, 32_000, 44_100, 48_000] {
            let sfb = ScalefacBand::for_sample_rate(sr).expect("supported sample rate");
            assert_eq!(sfb.l[0], 0);
            assert_eq!(sfb.l[SBMAX_L], 576);
            assert_eq!(sfb.psfb21[0], sfb.l[21]);
            assert_eq!(sfb.psfb21[PSFB21], 576);
            assert_eq!(sfb.s[0], 0);
            assert_eq!(sfb.s[SBMAX_S], 192);
            assert_eq!(sfb.psfb12[0], sfb.s[12]);
            assert_eq!(sfb.psfb12[PSFB12], 192);
            for w in sfb.l.windows(2) {
                assert!(w[0] < w[1], "non-monotonic long sfb at {sr} Hz");
            }
            for w in sfb.s.windows(2) {
                assert!(w[0] < w[1], "non-monotonic short sfb at {sr} Hz");
            }
        }
    }

    #[test]
    fn ath_and_quant_tables_match_lame_reference_properties() {
        let sfb = ScalefacBand::for_sample_rate(48_000).unwrap();
        let ath = AthTables::compute(48_000, &sfb, 2.0, 0.0);
        // Human hearing is most sensitive around 3.3-3.5 kHz (long sfb 11..13 at 48 kHz)
        assert!(ath.l[12] < ath.l[0]);
        assert!(ath.l[12] < ath.l[21]);

        let qt = QuantTables::new();
        assert_eq!(qt.pow43[0], 0.0);
        assert!((qt.pow43[8] - 16.0).abs() < 1e-5);
        assert!((qt.ipow20[210] - 1.0).abs() < 1e-6);
        assert!((qt.pow20[210 + Q_MAX2] - 1.0).abs() < 1e-6);
    }
}
