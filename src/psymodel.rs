// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `psymodel.c`, `presets.c` psychoacoustic tunings, and `encoder.c` ATH/M-S stages.

use std::f64::consts::{LN_10, PI, SQRT_2};

use crate::fft::FftTables;
use crate::frame::{PsyRatio, PsyXmin};
use crate::tables::{
    BLKSIZE, BLKSIZE_S, CBANDS, HBLKSIZE, HBLKSIZE_S, MPG_MD_LR_LR, MPG_MD_MS_LR, NORM_TYPE,
    SBMAX_L, SBMAX_S, SHORT_TYPE, START_TYPE, STOP_TYPE, ScalefacBand, ath_formula_gb, freq2bark,
};
use crate::{ChannelMode, RateMode};

const DELBARK: f32 = 0.34;
const NSFIRLEN: usize = 21;
const LN_TO_LOG10: f64 = LN_10 / 10.0;
const LOG10_LN: f32 = LN_10 as f32;

const RPELEV: f32 = 2.0;
const RPELEV2: f32 = 16.0;

const VO_SCALE: f32 = 1.0 / (14_752.0 * 14_752.0) / ((BLKSIZE / 2) as f32);
const TEMPORALMASK_SUSTAIN_SEC: f64 = 0.01;

const NS_PREECHO_ATT0: f32 = 0.8;
const NS_PREECHO_ATT1: f32 = 0.6;
const NS_PREECHO_ATT2: f32 = 0.3;

const NS_MSFIX: f32 = 3.5;
const NSATTACKTHRE: f32 = 4.4;
const NSATTACKTHRE_S: f32 = 25.0;

const MA_MAX_I1: f32 = 3.651_741_3; // 10^((8 + 1) / 16)
const MA_MAX_I2: f32 = 31.622_776; // 10^((23 + 1) / 16)

/// Tonality-to-masking attenuation table (`psymodel.c:tab`, 0 dB TMN down to -9.3 dB NMT).
const MASK_TAB: [f32; 9] = [
    1.0, 0.79433, 0.63096, 0.63096, 0.63096, 0.63096, 0.63096, 0.25119, 0.11749,
];

const TAB_MASK_ADD_DELTA: [i32; 9] = [2, 2, 2, 1, 1, 1, 0, 0, -1];

const MASK_ADD_TABLE2: [f32; 10] = [
    1.33352 * 1.33352,
    1.35879 * 1.35879,
    1.38454 * 1.38454,
    1.39497 * 1.39497,
    1.40548 * 1.40548,
    1.3537 * 1.3537,
    1.30382 * 1.30382,
    1.22321 * 1.22321,
    1.14758 * 1.14758,
    1.0,
];

const REGCOEF_S: [f32; 12] = [
    11.8, 13.6, 17.2, 32.0, 46.5, 51.3, 57.5, 67.1, 71.5, 84.6, 97.6, 130.0,
];

const REGCOEF_L: [f32; 21] = [
    6.8, 5.8, 5.8, 6.4, 6.5, 9.9, 12.1, 14.4, 15.0, 18.9, 21.6, 26.9, 34.2, 40.2, 46.8, 56.5,
    60.7, 73.9, 85.7, 93.4, 126.1,
];

const HPF_FIRCOEF: [f32; 10] = [
    -8.65163e-18 * 2.0,
    -0.00851586 * 2.0,
    -6.74764e-18 * 2.0,
    0.0209036 * 2.0,
    -3.36639e-17 * 2.0,
    -0.0438162 * 2.0,
    -1.54175e-17 * 2.0,
    0.0931738 * 2.0,
    -5.52212e-17 * 2.0,
    -0.313819 * 2.0,
];

/// Short-block window coupling policy (`short_block_t` in LAME).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShortBlockPolicy {
    /// Couple left and right channels so both switch to short blocks together (LAME Joint Stereo default).
    Coupled,
    /// Allow independent per-channel short blocks (`ChannelMode::Stereo` / `ChannelMode::Mono`).
    Allowed,
    /// Disable short blocks completely.
    Dispensed,
    /// Force short blocks on every granule.
    Forced,
}

/// Psychoacoustic tuning parameters derived from LAME's `presets.c` tables.
#[derive(Debug, Clone, Copy)]
pub struct PsyTuning {
    /// Attack threshold for Left, Right, and Mid channels (`st_lrm`).
    pub attack_thre_lrm: f32,
    /// Attack threshold for Side channel (`st_s`).
    pub attack_thre_s: f32,
    /// Mid/Side masking fix factor (`msfix`).
    pub msfix: f32,
    /// Low-frequency tonal masking clamp (`minval`).
    pub minval: f32,
    /// ATH curve shape parameter (`ath_curve`).
    pub ath_curve: f32,
    /// ATH offset in dB (`-ath_lower`).
    pub ath_offset_db: f32,
    /// Auto-ATH adjustment sensitivity in dB (`ath_sensitivity`).
    pub ath_sensitivity_db: f32,
    /// Quantizer global masking multiplier (`sv_qnt.masking_lower`, `10^(masking_adj * 0.1)`).
    pub quant_masking_lower: f32,
    /// Short-block masking multiplier (`10^(masking_adj_short * 0.1)`).
    pub quant_masking_lower_short: f32,
    /// Effective VBR quality index (`0..=9`) for `sk[]` slope selection.
    pub vbr_q: usize,
    /// Whether safe joint stereo (`msfix = 1.0` fallback) is active.
    pub use_safe_joint_stereo: bool,
    /// Inter-channel masking ratio (`interChRatio`).
    pub interch: f32,
    /// Enable `scalefac_scale` search (`sfscale`).
    pub sfscale: bool,
    /// Enable adaptive ATH (`use_adjust`).
    pub ath_use_adjust: bool,
    /// Short-block coupling mode.
    pub short_blocks: ShortBlockPolicy,
    /// Force short-block calculation even on long granules (`experimentalZ`).
    pub force_short_block_calc: bool,
}

impl PsyTuning {
    /// Computes LAME 3.100 `presets.c` psychoacoustic parameters for `(rate_mode, channel_mode)`.
    pub fn from_config(rate_mode: RateMode, channel_mode: ChannelMode) -> Self {
        let short_blocks = match channel_mode {
            ChannelMode::JointStereo | ChannelMode::Stereo => ShortBlockPolicy::Coupled,
            ChannelMode::Mono => ShortBlockPolicy::Allowed,
        };

        match rate_mode {
            RateMode::Vbr { quality } => {
                // `vbr_mt_psy_switch_map` from `presets.c` (q = 0..=9)
                const VBR_MAP: [(f32, f32, f32, f32, f32, f32, f32, bool, f32, f32, f32); 10] = [
                    // (st_lrm, st_s, mask_l, mask_s, ath_lower, ath_curve, ath_sens, safejoint, msfix, minval, interch)
                    (4.20, 25.0, -6.8, -6.8, 7.1, 1.0, 0.0, true, 1.000, 5.0, 0.0),
                    (4.20, 25.0, -4.8, -4.8, 5.4, 1.4, -1.0, true, 1.122, 5.0, 0.0),
                    (4.20, 25.0, -2.6, -2.6, 3.7, 2.0, -3.0, true, 1.288, 5.0, 0.0),
                    (4.20, 25.0, -1.6, -1.6, 2.0, 2.0, -5.0, true, 1.479, 5.0, 0.0),
                    (4.20, 25.0, 0.0, 0.0, 0.0, 2.0, -8.0, true, 1.698, 5.0, 0.0),
                    (4.20, 25.0, 1.3, 1.3, -6.0, 3.5, -11.0, true, 1.950, 5.0, 0.0),
                    (4.50, 100.0, 2.2, 2.3, -12.0, 6.0, -14.0, true, 2.239, 3.0, 0.0),
                    (4.80, 200.0, 2.7, 2.7, -18.0, 9.0, -17.0, true, 2.570, 1.0, 0.0),
                    (5.30, 300.0, 2.8, 2.8, -21.0, 10.0, -23.0, false, 2.951, 0.0, 0.0002),
                    (6.60, 300.0, 2.8, 2.8, -23.0, 11.0, -25.0, false, 3.388, 0.0, 0.0006),
                ];
                let q = (quality.min(9)) as usize;
                let (
                    st_lrm,
                    st_s,
                    mask_l,
                    mask_s,
                    ath_lower,
                    ath_curve,
                    ath_sens,
                    safejoint,
                    msfix,
                    minval,
                    interch,
                ) = VBR_MAP[q];

                Self {
                    attack_thre_lrm: st_lrm,
                    attack_thre_s: st_s,
                    msfix,
                    minval,
                    ath_curve,
                    ath_offset_db: -ath_lower,
                    ath_sensitivity_db: ath_sens,
                    quant_masking_lower: 10.0_f32.powf(mask_l * 0.1),
                    quant_masking_lower_short: 10.0_f32.powf(mask_s * 0.1),
                    vbr_q: q,
                    use_safe_joint_stereo: safejoint,
                    interch,
                    sfscale: true,
                    ath_use_adjust: true,
                    short_blocks,
                    force_short_block_calc: false,
                }
            }
            RateMode::Cbr { kbps } | RateMode::Abr { target_kbps: kbps } => {
                // `abr_switch_map` from `presets.c`
                const ABR_MAP: [(u16, bool, f32, f32, f32, f32, f32, f32, f32, bool); 17] = [
                    // (kbps, safejoint, nsmsfix, st_lrm, st_s, mask_adj, ath_lwr, ath_curve, interch, sfscale)
                    (8, false, 0.0, 6.60, 145.0, 0.0, -30.0, 11.0, 0.0012, true),
                    (16, false, 0.0, 6.60, 145.0, 0.0, -25.0, 11.0, 0.0010, true),
                    (24, false, 0.0, 6.60, 145.0, 0.0, -20.0, 11.0, 0.0010, true),
                    (32, false, 0.0, 6.60, 145.0, 0.0, -15.0, 11.0, 0.0010, true),
                    (40, false, 0.0, 6.60, 145.0, 0.0, -10.0, 11.0, 0.0009, true),
                    (48, false, 0.0, 6.60, 145.0, 0.0, -10.0, 11.0, 0.0009, true),
                    (56, false, 0.0, 6.60, 145.0, 0.0, -6.0, 11.0, 0.0008, true),
                    (64, false, 0.0, 6.60, 145.0, 0.0, -2.0, 11.0, 0.0008, true),
                    (80, false, 0.0, 6.60, 145.0, 0.0, 0.0, 8.0, 0.0007, true),
                    (96, false, 2.50, 6.60, 145.0, 0.0, 1.0, 5.5, 0.0006, true),
                    (112, false, 2.25, 6.60, 145.0, 0.0, 2.0, 4.5, 0.0005, true),
                    (128, false, 1.95, 6.40, 140.0, 0.0, 3.0, 4.0, 0.0002, true),
                    (160, true, 1.79, 6.00, 135.0, -2.0, 5.0, 3.5, 0.0, true),
                    (192, true, 1.49, 5.60, 125.0, -4.0, 7.0, 3.0, 0.0, false),
                    (224, true, 1.25, 5.20, 125.0, -6.0, 9.0, 2.0, 0.0, false),
                    (256, true, 0.97, 5.20, 125.0, -8.0, 10.0, 1.0, 0.0, false),
                    (320, true, 0.90, 5.20, 125.0, -10.0, 12.0, 0.0, 0.0, false),
                ];

                let mut best = ABR_MAP[0];
                for &entry in &ABR_MAP[1..] {
                    if (i32::from(entry.0) - i32::from(kbps)).abs()
                        < (i32::from(best.0) - i32::from(kbps)).abs()
                    {
                        best = entry;
                    }
                }
                let (
                    abr_kbps,
                    safejoint,
                    nsmsfix,
                    st_lrm,
                    st_s,
                    mask_adj,
                    ath_lower,
                    ath_curve,
                    interch,
                    sfscale,
                ) = best;

                let mask_adj_short = if mask_adj > 0.0 {
                    mask_adj * 0.9
                } else {
                    mask_adj * 1.1
                };
                let effective_msfix = if nsmsfix > 0.0 {
                    nsmsfix
                } else if safejoint {
                    1.0
                } else {
                    NS_MSFIX
                };

                Self {
                    attack_thre_lrm: st_lrm,
                    attack_thre_s: st_s,
                    msfix: effective_msfix,
                    minval: 5.0 * (f32::from(abr_kbps) / 320.0),
                    ath_curve,
                    ath_offset_db: -ath_lower,
                    ath_sensitivity_db: 0.0,
                    quant_masking_lower: 10.0_f32.powf(mask_adj * 0.1),
                    quant_masking_lower_short: 10.0_f32.powf(mask_adj_short * 0.1),
                    vbr_q: 4, // LAME default `VBR_q = 4` for CBR/ABR
                    use_safe_joint_stereo: safejoint,
                    interch,
                    sfscale,
                    ath_use_adjust: true,
                    short_blocks,
                    force_short_block_calc: false,
                }
            }
        }
    }
}

/// Partition-band to scale-factor-band mapping constants (`PsyConst_CB2SB_t`).
#[derive(Debug, Clone)]
pub struct PsyCb2Sb {
    /// Per-partition masking threshold adjustment (`masking_lower[CBANDS]`).
    pub masking_lower: [f32; CBANDS],
    /// Low-frequency tonal masking cap (`minval[CBANDS]`).
    pub minval: [f32; CBANDS],
    /// Reciprocal `1.0 / numlines[b]` (`rnumlines[CBANDS]`).
    pub rnumlines: [f32; CBANDS],
    /// Stereo demasking ratio per partition band (`mld_cb[CBANDS]`).
    pub mld_cb: [f32; CBANDS],
    /// Stereo demasking ratio per scale-factor band (`mld[SBMAX_L]`).
    pub mld: [f32; SBMAX_L],
    /// Fractional partition weight at scale-factor transition (`bo_weight[SBMAX_L]`).
    pub bo_weight: [f32; SBMAX_L],
    /// Non-zero spreading function `[first, last]` masker range per partition (`s3ind[CBANDS][2]`).
    pub s3ind: [[usize; 2]; CBANDS],
    /// Number of FFT spectral lines in each Bark partition (`numlines[CBANDS]`).
    pub numlines: [usize; CBANDS],
    /// Midpoint partition index for each scale-factor band (`bm[SBMAX_L]`).
    pub bm: [usize; SBMAX_L],
    /// Boundary partition index for each scale-factor band (`bo[SBMAX_L]`).
    pub bo: [usize; SBMAX_L],
    /// Number of active Bark partition bands (`< CBANDS`).
    pub npart: usize,
    /// Number of scale-factor bands (`SBMAX_L` or `SBMAX_S`).
    pub n_sb: usize,
    /// Flattened non-zero spreading-function matrix entries (`s3`).
    pub s3: Vec<f32>,
}

impl Default for PsyCb2Sb {
    fn default() -> Self {
        Self {
            masking_lower: [1.0; CBANDS],
            minval: [0.0; CBANDS],
            rnumlines: [0.0; CBANDS],
            mld_cb: [1.0; CBANDS],
            mld: [1.0; SBMAX_L],
            bo_weight: [0.0; SBMAX_L],
            s3ind: [[0; 2]; CBANDS],
            numlines: [0; CBANDS],
            bm: [0; SBMAX_L],
            bo: [0; SBMAX_L],
            npart: 0,
            n_sb: 0,
            s3: Vec::new(),
        }
    }
}

/// Dynamic ATH auto-level state (`gfc->ATH` fields updated per frame by `adjust_ATH`).
#[derive(Debug, Clone)]
pub struct AthState {
    /// Enable dynamic ATH floor lowering during quiet passages.
    pub use_adjust: bool,
    /// Sensitivity multiplier (`10^(-athaa_sensitivity / 10)`).
    pub aa_sensitivity_p: f32,
    /// Current ATH multiplication factor (`0.000625 ..= 1.0`).
    pub adjust_factor: f32,
    /// Target ATH multiplication limit from preceding frame.
    pub adjust_limit: f32,
    /// Per-frame ATH decay rate (`12 dB/sec`).
    pub decay: f32,
    /// Static ATH offset factor (`10^(ath_offset_db * 0.1)`).
    pub ath_offset_factor: f32,
    /// Long-block convolution-band ATH floor (`cb_l[CBANDS]`).
    pub cb_l: [f32; CBANDS],
    /// Short-block convolution-band ATH floor (`cb_s[CBANDS]`).
    pub cb_s: [f32; CBANDS],
    /// Normalized equal-loudness weights (`eql_w[BLKSIZE / 2]`).
    pub eql_w: [f32; BLKSIZE / 2],
}

/// Output of one granule's psychoacoustic analysis (`L3psycho_anal_vbr`).
#[derive(Debug, Clone, Copy)]
pub struct GranulePsyResult {
    /// Delayed L/R masking thresholds & energies for this granule.
    pub masking_lr: [PsyRatio; 2],
    /// Delayed Mid/Side masking thresholds & energies for this granule.
    pub masking_ms: [PsyRatio; 2],
    /// L/R perceptual entropy (`pe[2]`).
    pub pe_lr: [f32; 2],
    /// Mid/Side perceptual entropy (`pe_MS[2]`).
    pub pe_ms: [f32; 2],
    /// Total spectral energy `[L, R, Mid, Side]` (`tot_ener[4]`).
    pub tot_ener: [f32; 4],
    /// Side-to-total energy ratio `Side / (Mid + Side)` (`0.0` = mono, `0.5` = uncorrelated).
    pub ms_ener_ratio: f32,
    /// Final resolved window block types `[ch0, ch1]` (`NORM_TYPE`, `START_TYPE`, `SHORT_TYPE`, `STOP_TYPE`).
    pub block_type: [usize; 2],
}

/// Persistent LAME `nspsytune` / `vbrpsy` psychoacoustic analyzer (`PsyConst_t` + `PsyStateVar_t`).
#[derive(Debug, Clone)]
pub struct PsyModel {
    /// Long-block Bark partition constants (`gd->l`).
    pub l: PsyCb2Sb,
    /// Short-block Bark partition constants (`gd->s`).
    pub s: PsyCb2Sb,
    /// Long-FFT to short-SFB fallback mapping (`gd->l_to_s`).
    pub l_to_s: PsyCb2Sb,
    /// Attack intensity thresholds `[L, R, Mid, Side]`.
    pub attack_threshold: [f32; 4],
    /// Temporal masking sustain decay factor.
    pub decay: f32,
    /// Active preset tuning parameters.
    pub tuning: PsyTuning,
    /// Active channel mode.
    pub channel_mode: ChannelMode,
    /// Number of output channels (`1` or `2`).
    pub channels_out: usize,
    /// Number of granules per frame (`1` or `2`).
    pub granules_per_frame: usize,
    /// Precomputed Blackman & Hann FHT windows.
    pub fft: FftTables,
    /// Dynamic ATH state and equal-loudness weights.
    pub ath: AthState,

    // --- Mutable granule-to-granule state (`PsyStateVar_t`) ---
    nb_l1: [[f32; CBANDS]; 4],
    nb_l2: [[f32; CBANDS]; 4],
    nb_s1: [[f32; CBANDS]; 4],
    nb_s2: [[f32; CBANDS]; 4],
    thm: [PsyXmin; 4],
    en: [PsyXmin; 4],
    loudness_sq_save: [f32; 2],
    /// Per-granule, per-channel squared loudness approximation (`ov_psy.loudness_sq[2][2]`).
    pub loudness_sq: [[f32; 2]; 2],
    tot_ener: [f32; 4],
    last_en_subshort: [[f32; 9]; 4],
    last_attacks: [i32; 4],
    blocktype_old: [usize; 2],
}

impl PsyModel {
    /// Initializes all LAME `psymodel_init` tables and state variables for `sample_rate_hz`.
    pub fn new(
        sample_rate_hz: u32,
        channel_mode: ChannelMode,
        granules_per_frame: usize,
        sfb: &ScalefacBand,
        tuning: PsyTuning,
    ) -> Self {
        let sfreq = sample_rate_hz as f32;
        let channels_out = if channel_mode == ChannelMode::Mono {
            1
        } else {
            2
        };

        let bvl_a = 13.0_f64;
        let bvl_b = 24.0_f64;
        let snr_l_a = 0.0_f64;
        let snr_l_b = 0.0_f64;
        let snr_s_a = -8.25_f64;
        let snr_s_b = -4.5_f64;
        let xav = 10.0_f64;
        let xbv = 12.0_f64;
        let minval_low = -f64::from(tuning.minval);

        // 1. Long-block partition geometry & spreading function
        let mut l = PsyCb2Sb::default();
        init_numline(&mut l, sfreq, BLKSIZE, 576, SBMAX_L, &sfb.l);
        let mut bval = [0.0_f32; CBANDS];
        let mut bval_width = [0.0_f32; CBANDS];
        compute_bark_values(&l, sfreq, BLKSIZE, &mut bval, &mut bval_width);

        let mut norm = [0.0_f32; CBANDS];
        for i in 0..l.npart {
            let mut snr = snr_l_a;
            if f64::from(bval[i]) >= bvl_a {
                snr = snr_l_b * (f64::from(bval[i]) - bvl_a) / (bvl_b - bvl_a)
                    + snr_l_a * (bvl_b - f64::from(bval[i])) / (bvl_b - bvl_a);
            }
            norm[i] = 10.0_f64.powf(snr / 10.0) as f32;
        }
        init_s3_values(&mut l.s3, &mut l.s3ind, l.npart, &bval, &bval_width, &norm);

        let mut cb_l = [0.0_f32; CBANDS];
        let mut j = 0usize;
        for i in 0..l.npart {
            let mut min_ath = f32::MAX;
            for _ in 0..l.numlines[i] {
                let freq_khz = sfreq * (j as f32) / (1000.0 * (BLKSIZE as f32));
                let level_db = ath_formula_gb(freq_khz * 1000.0, tuning.ath_curve, 0.1, 24.0) - 20.0;
                let level = 10.0_f32.powf(0.1 * level_db) * (l.numlines[i] as f32);
                if min_ath > level {
                    min_ath = level;
                }
                j += 1;
            }
            cb_l[i] = min_ath;

            let mut x = 20.0 * (f64::from(bval[i]) / xav - 1.0);
            if x > 6.0 {
                x = 30.0;
            }
            if x < minval_low {
                x = minval_low;
            }
            if sample_rate_hz < 44_000 {
                x = 30.0;
            }
            x -= 8.0;
            l.minval[i] = (10.0_f64.powf(x / 10.0) * (l.numlines[i] as f64)) as f32;
        }

        // 2. Short-block partition geometry & spreading function
        let mut s = PsyCb2Sb::default();
        init_numline(&mut s, sfreq, BLKSIZE_S, 192, SBMAX_S, &sfb.s);
        compute_bark_values(&s, sfreq, BLKSIZE_S, &mut bval, &mut bval_width);

        let mut cb_s = [0.0_f32; CBANDS];
        j = 0;
        for i in 0..s.npart {
            let mut snr = snr_s_a;
            if f64::from(bval[i]) >= bvl_a {
                snr = snr_s_b * (f64::from(bval[i]) - bvl_a) / (bvl_b - bvl_a)
                    + snr_s_a * (bvl_b - f64::from(bval[i])) / (bvl_b - bvl_a);
            }
            norm[i] = 10.0_f64.powf(snr / 10.0) as f32;

            let mut min_ath = f32::MAX;
            for _ in 0..s.numlines[i] {
                let freq_khz = sfreq * (j as f32) / (1000.0 * (BLKSIZE_S as f32));
                let level_db = ath_formula_gb(freq_khz * 1000.0, tuning.ath_curve, 0.1, 24.0) - 20.0;
                let level = 10.0_f32.powf(0.1 * level_db) * (s.numlines[i] as f32);
                if min_ath > level {
                    min_ath = level;
                }
                j += 1;
            }
            cb_s[i] = min_ath;

            let bv = f64::from(bval[i]);
            let mut x = 7.0 * (bv / xbv - 1.0);
            if bv > xbv {
                x *= 1.0 + (1.0 + x).ln() * 3.1;
            }
            if bv < xbv {
                x *= 1.0 + (1.0 - x).ln() * 2.3;
            }
            if x > 6.0 {
                x = 30.0;
            }
            if x < minval_low {
                x = minval_low;
            }
            if sample_rate_hz < 44_000 {
                x = 30.0;
            }
            x -= 8.0;
            s.minval[i] = (10.0_f64.powf(x / 10.0) * (s.numlines[i] as f64)) as f32;
        }
        init_s3_values(&mut s.s3, &mut s.s3ind, s.npart, &bval, &bval_width, &norm);

        for b in 0..l.npart {
            if l.s3ind[b][1] > l.npart - 1 {
                l.s3ind[b][1] = l.npart - 1;
            }
        }

        // 3. Per-partition `masking_lower` frequency slope (`psymodel.c:2141-2162`)
        const SK: [f32; 11] = [
            -7.4, -7.4, -7.4, -9.5, -7.4, -6.1, -5.5, -4.7, -4.7, -4.7, -4.7,
        ];
        let sk_val = if tuning.vbr_q < 4 {
            SK[0]
        } else {
            SK[tuning.vbr_q.min(10)]
        };
        for b in 0..s.npart {
            let m = ((s.npart - b) as f32) / (s.npart as f32);
            s.masking_lower[b] = 10.0_f32.powf(sk_val * m * 0.1);
        }
        for b in 0..l.npart {
            let m = ((l.npart - b) as f32) / (l.npart as f32);
            l.masking_lower[b] = 10.0_f32.powf(sk_val * m * 0.1);
        }

        // 4. `l_to_s` mapping (long-FFT partitions projected onto short scale-factor bands)
        let mut l_to_s = l.clone();
        init_numline(&mut l_to_s, sfreq, BLKSIZE, 192, SBMAX_S, &sfb.s);

        // 5. Equal-loudness weights (`eql_w[0..512]`) and dynamic ATH decay
        let freq_inc = sfreq / (BLKSIZE as f32);
        let mut freq = 0.0_f32;
        let mut eql_w = [0.0_f32; BLKSIZE / 2];
        let mut eql_balance = 0.0_f64;
        for slot in &mut eql_w {
            freq += freq_inc;
            let w = 1.0 / 10.0_f64.powf(f64::from(ath_formula_gb(freq, tuning.ath_curve, 0.1, 24.0)) / 10.0);
            *slot = w as f32;
            eql_balance += w;
        }
        if eql_balance > 0.0 {
            let inv_bal = (1.0 / eql_balance) as f32;
            for slot in &mut eql_w {
                *slot *= inv_bal;
            }
        }

        let frame_duration = 576.0 * (granules_per_frame as f64) / f64::from(sfreq);
        let ath_decay = 10.0_f64.powf(-12.0 / 10.0 * frame_duration) as f32;
        let temporal_decay =
            (-LN_10 / (TEMPORALMASK_SUSTAIN_SEC * f64::from(sfreq) / 192.0)).exp() as f32;

        let x_att = if tuning.attack_thre_lrm > 0.0 {
            tuning.attack_thre_lrm
        } else {
            NSATTACKTHRE
        };
        let y_att = if tuning.attack_thre_s > 0.0 {
            tuning.attack_thre_s
        } else {
            NSATTACKTHRE_S
        };

        let init_xmin = PsyXmin {
            l: [1.0e20; SBMAX_L],
            s: [[1.0e20; 3]; SBMAX_S],
        };

        Self {
            l,
            s,
            l_to_s,
            attack_threshold: [x_att, x_att, x_att, y_att],
            decay: temporal_decay,
            tuning,
            channel_mode,
            channels_out,
            granules_per_frame,
            fft: FftTables::new(),
            ath: AthState {
                use_adjust: tuning.ath_use_adjust,
                aa_sensitivity_p: 10.0_f32.powf(-tuning.ath_sensitivity_db / 10.0),
                adjust_factor: 0.01,
                adjust_limit: 1.0,
                decay: ath_decay,
                ath_offset_factor: 10.0_f32.powf(tuning.ath_offset_db * 0.1),
                cb_l,
                cb_s,
                eql_w,
            },
            nb_l1: [[1.0e20; CBANDS]; 4],
            nb_l2: [[1.0e20; CBANDS]; 4],
            nb_s1: [[1.0; CBANDS]; 4],
            nb_s2: [[1.0; CBANDS]; 4],
            thm: [init_xmin; 4],
            en: [init_xmin; 4],
            loudness_sq_save: [0.0; 2],
            loudness_sq: [[0.0; 2]; 2],
            tot_ener: [0.0; 4],
            last_en_subshort: [[10.0; 9]; 4],
            last_attacks: [0; 4],
            blocktype_old: [NORM_TYPE; 2],
        }
    }

    /// Runs LAME's `L3psycho_anal_vbr` for granule `gr_out` (`0` or `1`).
    ///
    /// `buf_l` and `buf_r` must each contain at least `BLKSIZE` (`1024`) PCM samples in LAME's
    /// `[-32768.0, 32767.0]` scale starting at `&inbuf[ch][576 + gr_out * 576 - FFTOFFSET]`.
    pub fn analyze_granule(
        &mut self,
        gr_out: usize,
        buf_l: &[f32],
        buf_r: &[f32],
    ) -> GranulePsyResult {
        assert!(buf_l.len() >= BLKSIZE);
        if self.channels_out == 2 {
            assert!(buf_r.len() >= BLKSIZE);
        }

        let n_chn_psy = if self.channel_mode == ChannelMode::JointStereo {
            4
        } else {
            self.channels_out
        };

        let last_thm = self.thm;

        let mut masking_lr = [PsyRatio::default(); 2];
        let mut masking_ms = [PsyRatio::default(); 2];
        let mut tot_ener_out = [0.0_f32; 4];
        let mut sub_short_factor = [[1.0_f32; 3]; 4];
        let mut ns_attacks = [[0_i32; 4]; 4];
        let mut uselongblock = [true; 2];

        // 1. High-pass fs/4 transient attack detection & 1-granule delayed ratio copy
        self.attack_detection(
            buf_l,
            buf_r,
            n_chn_psy,
            &mut masking_lr,
            &mut masking_ms,
            &mut tot_ener_out,
            &mut sub_short_factor,
            &mut ns_attacks,
            &mut uselongblock,
        );

        self.compute_block_type(&mut uselongblock);

        // 2. Long-block FHT, loudness approximation, and Bark additive masking
        let mut wsamp_l = [[0.0_f32; BLKSIZE]; 2];
        let mut fftenergy = [0.0_f32; HBLKSIZE];
        let mut eb = [[0.0_f32; CBANDS]; 4];
        let mut thr = [[0.0_f32; CBANDS]; 4];

        let ath_factor = if self.tuning.msfix > 0.0 {
            self.ath.ath_offset_factor * self.ath.adjust_factor
        } else {
            1.0
        };

        for chn in 0..n_chn_psy {
            let ch01 = chn & 1;
            if chn < 2 {
                self.fft.fft_long(&mut wsamp_l[ch01], chn, buf_l, buf_r);
            } else if chn == 2 {
                let sqrt2_half = (SQRT_2 * 0.5) as f32;
                for j in (0..BLKSIZE).rev() {
                    let l_val = wsamp_l[0][j];
                    let r_val = wsamp_l[1][j];
                    wsamp_l[0][j] = (l_val + r_val) * sqrt2_half;
                    wsamp_l[1][j] = (l_val - r_val) * sqrt2_half;
                }
            }

            fftenergy[0] = wsamp_l[ch01][0] * wsamp_l[ch01][0];
            for j in (0..(BLKSIZE / 2)).rev() {
                let idx = BLKSIZE / 2 - j;
                let re = wsamp_l[ch01][idx];
                let im = wsamp_l[ch01][BLKSIZE / 2 + j];
                fftenergy[idx] = (re * re + im * im) * 0.5;
            }

            let mut totalenergy = 0.0_f32;
            for & val in &fftenergy[11..HBLKSIZE] {
                totalenergy += val;
            }
            self.tot_ener[chn] = totalenergy;

            if chn < 2 {
                self.loudness_sq[gr_out][chn] = self.loudness_sq_save[chn];
                self.loudness_sq_save[chn] = psycho_loudness_approx(&fftenergy, &self.ath.eql_w);
            }

            self.compute_masking_l(&fftenergy, &mut eb[chn], &mut thr[chn], chn);
        }

        if self.channel_mode == ChannelMode::JointStereo && uselongblock[0] && uselongblock[1] {
            compute_ms_thresholds(
                &eb,
                &mut thr,
                &self.l.mld_cb,
                &self.ath.cb_l,
                ath_factor,
                self.tuning.msfix,
                self.l.npart,
            );
        }

        for chn in 0..n_chn_psy {
            convert_partition2scalefac(&self.l, &eb[chn], &thr[chn], &mut self.en[chn].l, &mut self.thm[chn].l);
            let mut enn_s = [0.0_f32; SBMAX_L];
            let mut thm_s = [0.0_f32; SBMAX_L];
            convert_partition2scalefac(&self.l_to_s, &eb[chn], &thr[chn], &mut enn_s, &mut thm_s);
            for sb in 0..SBMAX_S {
                let tmp_enn = enn_s[sb];
                let tmp_thm = thm_s[sb] * (1.0 / 64.0);
                self.en[chn].s[sb] = [tmp_enn; 3];
                self.thm[chn].s[sb] = [tmp_thm; 3];
            }
        }

        // 3. Short-block FHT, additive masking, and sub-block pre-echo control
        let force_short = self.tuning.force_short_block_calc;
        let mut wsamp_s = [[[0.0_f32; BLKSIZE_S]; 3]; 2];
        let mut fftenergy_s = [[0.0_f32; HBLKSIZE_S]; 3];

        for sblock in 0..3 {
            for chn in 0..n_chn_psy {
                let ch01 = chn & 1;
                if uselongblock[ch01] && !force_short {
                    if sblock == 0 {
                        let n = self.s.npart;
                        for b in 0..n {
                            self.nb_s2[chn][b] = self.nb_s1[chn][b];
                        }
                    }
                } else {
                    if sblock == 0 && chn < 2 {
                        self.fft.fft_short(&mut wsamp_s[ch01], chn, buf_l, buf_r);
                    }
                    if chn == 2 {
                        let sqrt2_half = (SQRT_2 * 0.5) as f32;
                        for j in (0..BLKSIZE_S).rev() {
                            let l_val = wsamp_s[0][sblock][j];
                            let r_val = wsamp_s[1][sblock][j];
                            wsamp_s[0][sblock][j] = (l_val + r_val) * sqrt2_half;
                            wsamp_s[1][sblock][j] = (l_val - r_val) * sqrt2_half;
                        }
                    }

                    fftenergy_s[sblock][0] = wsamp_s[ch01][sblock][0] * wsamp_s[ch01][sblock][0];
                    for j in (0..(BLKSIZE_S / 2)).rev() {
                        let idx = BLKSIZE_S / 2 - j;
                        let re = wsamp_s[ch01][sblock][idx];
                        let im = wsamp_s[ch01][sblock][BLKSIZE_S / 2 + j];
                        fftenergy_s[sblock][idx] = (re * re + im * im) * 0.5;
                    }

                    self.compute_masking_s(
                        &fftenergy_s[sblock],
                        &mut eb[chn],
                        &mut thr[chn],
                        chn,
                    );
                }
            }

            if self.channel_mode == ChannelMode::JointStereo && !uselongblock[0] && !uselongblock[1]
            {
                compute_ms_thresholds(
                    &eb,
                    &mut thr,
                    &self.s.mld_cb,
                    &self.ath.cb_s,
                    ath_factor,
                    self.tuning.msfix,
                    self.s.npart,
                );
            }

            for chn in 0..n_chn_psy {
                let ch01 = chn & 1;
                if !uselongblock[ch01] || force_short {
                    let mut enn_s = [0.0_f32; SBMAX_L];
                    let mut thm_s = [0.0_f32; SBMAX_L];
                    convert_partition2scalefac(&self.s, &eb[chn], &thr[chn], &mut enn_s, &mut thm_s);
                    for sb in 0..SBMAX_S {
                        self.en[chn].s[sb][sblock] = enn_s[sb];
                        self.thm[chn].s[sb][sblock] = thm_s[sb];
                    }
                }
            }
        }

        // Short-block pre-echo control across the 3 sub-blocks
        let pcfact = 0.6_f32;
        for chn in 0..n_chn_psy {
            for sb in 0..SBMAX_S {
                let mut new_thmm = [0.0_f32; 3];
                for sblock in 0..3 {
                    let mut thmm = self.thm[chn].s[sb][sblock] * NS_PREECHO_ATT0;
                    let mut t1 = thmm;
                    let mut t2 = thmm;

                    let mut prev_thm = if sblock > 0 {
                        new_thmm[sblock - 1]
                    } else {
                        last_thm[chn].s[sb][2]
                    };

                    if ns_attacks[chn][sblock] >= 2 || ns_attacks[chn][sblock + 1] == 1 {
                        t1 = ns_interp(prev_thm, thmm, NS_PREECHO_ATT1 * pcfact);
                    }
                    thmm = t1.min(thmm);

                    if ns_attacks[chn][sblock] == 1 {
                        t2 = ns_interp(prev_thm, thmm, NS_PREECHO_ATT2 * pcfact);
                    } else if (sblock == 0 && self.last_attacks[chn] == 3)
                        || (sblock > 0 && ns_attacks[chn][sblock - 1] == 3)
                    {
                        prev_thm = match sblock {
                            0 => last_thm[chn].s[sb][1],
                            1 => last_thm[chn].s[sb][2],
                            _ => new_thmm[0],
                        };
                        t2 = ns_interp(prev_thm, thmm, NS_PREECHO_ATT2 * pcfact);
                    }

                    thmm = t1.min(thmm).min(t2);
                    thmm *= sub_short_factor[chn][sblock];
                    new_thmm[sblock] = thmm;
                }
                self.thm[chn].s[sb] = new_thmm;
            }
        }

        for chn in 0..n_chn_psy {
            self.last_attacks[chn] = ns_attacks[chn][2];
        }

        // 4. Final block-type state machine transition for previous granule
        let mut block_type = [NORM_TYPE; 2];
        for chn in 0..self.channels_out {
            let next_bt = if uselongblock[chn] {
                if self.blocktype_old[chn] == SHORT_TYPE {
                    STOP_TYPE
                } else {
                    NORM_TYPE
                }
            } else {
                if self.blocktype_old[chn] == NORM_TYPE {
                    self.blocktype_old[chn] = START_TYPE;
                }
                if self.blocktype_old[chn] == STOP_TYPE {
                    self.blocktype_old[chn] = SHORT_TYPE;
                }
                SHORT_TYPE
            };
            block_type[chn] = self.blocktype_old[chn];
            self.blocktype_old[chn] = next_bt;
        }

        // 5. Perceptual Entropy (`pe_lr` & `pe_ms`)
        let mut pe_lr = [0.0_f32; 2];
        let mut pe_ms = [0.0_f32; 2];
        for chn in 0..n_chn_psy {
            if chn > 1 {
                let is_short = block_type[0] == SHORT_TYPE || block_type[1] == SHORT_TYPE;
                pe_ms[chn - 2] = if is_short {
                    pecalc_s(&masking_ms[chn - 2], self.tuning.quant_masking_lower)
                } else {
                    pecalc_l(&masking_ms[chn - 2], self.tuning.quant_masking_lower)
                };
            } else {
                pe_lr[chn] = if block_type[chn] == SHORT_TYPE {
                    pecalc_s(&masking_lr[chn], self.tuning.quant_masking_lower)
                } else {
                    pecalc_l(&masking_lr[chn], self.tuning.quant_masking_lower)
                };
            }
        }

        let ms_ener_ratio = if self.channel_mode == ChannelMode::JointStereo {
            let denom = tot_ener_out[2] + tot_ener_out[3];
            if denom > 0.0 {
                tot_ener_out[3] / denom
            } else {
                0.0
            }
        } else {
            0.0
        };

        GranulePsyResult {
            masking_lr,
            masking_ms,
            pe_lr,
            pe_ms,
            tot_ener: tot_ener_out,
            ms_ener_ratio,
            block_type,
        }
    }

    /// Updates dynamic ATH adjustment after analyzing all granules of a frame (`encoder.c:adjust_ATH`).
    pub fn adjust_ath(&mut self) {
        if !self.ath.use_adjust {
            self.ath.adjust_factor = 1.0;
            return;
        }

        let mut max_pow = self.loudness_sq[0][0];
        let mut gr2_max = self.loudness_sq[1][0];
        if self.channels_out == 2 {
            max_pow += self.loudness_sq[0][1];
            gr2_max += self.loudness_sq[1][1];
        } else {
            max_pow += max_pow;
            gr2_max += gr2_max;
        }
        if self.granules_per_frame == 2 {
            max_pow = max_pow.max(gr2_max);
        }
        max_pow *= 0.5 * self.ath.aa_sensitivity_p;

        if max_pow > 0.03125 {
            if self.ath.adjust_factor >= 1.0 {
                self.ath.adjust_factor = 1.0;
            } else if self.ath.adjust_factor < self.ath.adjust_limit {
                self.ath.adjust_factor = self.ath.adjust_limit;
            }
            self.ath.adjust_limit = 1.0;
        } else {
            let adj_lim_new = 31.98 * max_pow + 0.000_625;
            if self.ath.adjust_factor >= adj_lim_new {
                self.ath.adjust_factor *= adj_lim_new * 0.075 + 0.925;
                if self.ath.adjust_factor < adj_lim_new {
                    self.ath.adjust_factor = adj_lim_new;
                }
            } else if self.ath.adjust_limit >= adj_lim_new {
                self.ath.adjust_factor = adj_lim_new;
            } else if self.ath.adjust_factor < self.ath.adjust_limit {
                self.ath.adjust_factor = self.ath.adjust_limit;
            }
            self.ath.adjust_limit = adj_lim_new;
        }
    }

    /// Selects `MPG_MD_MS_LR` vs `MPG_MD_LR_LR` for the current frame (`encoder.c` Stage 3).
    pub fn decide_ms_mode(&self, granules: &[GranulePsyResult]) -> u8 {
        if self.channel_mode != ChannelMode::JointStereo {
            return MPG_MD_LR_LR;
        }

        let mut sum_pe_ms = 0.0_f32;
        let mut sum_pe_lr = 0.0_f32;
        for g in granules.iter().take(self.granules_per_frame) {
            for ch in 0..self.channels_out {
                sum_pe_ms += g.pe_ms[ch];
                sum_pe_lr += g.pe_lr[ch];
            }
        }

        if sum_pe_ms <= sum_pe_lr {
            let g0 = &granules[0];
            let g_last = &granules[self.granules_per_frame - 1];
            if g0.block_type[0] == g0.block_type[1]
                && g_last.block_type[0] == g_last.block_type[1]
            {
                return MPG_MD_MS_LR;
            }
        }

        MPG_MD_LR_LR
    }

    #[allow(clippy::too_many_arguments)]
    fn attack_detection(
        &mut self,
        buf_l: &[f32],
        buf_r: &[f32],
        n_chn_psy: usize,
        masking_lr: &mut [PsyRatio; 2],
        masking_ms: &mut [PsyRatio; 2],
        energy_out: &mut [f32; 4],
        sub_short_factor: &mut [[f32; 3]; 4],
        ns_attacks: &mut [[i32; 4]; 4],
        uselongblock: &mut [bool; 2],
    ) {
        const FIR_START: usize = 576 - 350 - NSFIRLEN + 192; // 397
        let mut ns_hpfsmpl = [[0.0_f32; 576]; 2];

        for chn in 0..self.channels_out {
            let src = if chn == 0 { buf_l } else { buf_r };
            let firbuf = &src[FIR_START..];
            for i in 0..576 {
                let mut sum1 = firbuf[i + 10];
                let mut sum2 = 0.0_f32;
                let mut j = 0usize;
                while j < ((NSFIRLEN - 1) / 2) - 1 {
                    sum1 += HPF_FIRCOEF[j] * (firbuf[i + j] + firbuf[i + NSFIRLEN - j]);
                    sum2 +=
                        HPF_FIRCOEF[j + 1] * (firbuf[i + j + 1] + firbuf[i + NSFIRLEN - j - 1]);
                    j += 2;
                }
                ns_hpfsmpl[chn][i] = sum1 + sum2;
            }

            masking_lr[chn].en = self.en[chn];
            masking_lr[chn].thm = self.thm[chn];
            if n_chn_psy > 2 {
                masking_ms[chn].en = self.en[chn + 2];
                masking_ms[chn].thm = self.thm[chn + 2];
            }
        }

        for chn in 0..n_chn_psy {
            if chn == 2 {
                for i in 0..576 {
                    let l_val = ns_hpfsmpl[0][i];
                    let r_val = ns_hpfsmpl[1][i];
                    ns_hpfsmpl[0][i] = l_val + r_val;
                    ns_hpfsmpl[1][i] = l_val - r_val;
                }
            }

            let pf = &ns_hpfsmpl[chn & 1];
            let mut attack_intensity = [0.0_f32; 12];
            let mut en_subshort = [0.0_f32; 12];
            let mut en_short = [0.0_f32; 4];
            let mut ns_uselong = true;

            for i in 0..3 {
                en_subshort[i] = self.last_en_subshort[chn][i + 6];
                attack_intensity[i] = en_subshort[i] / self.last_en_subshort[chn][i + 4];
                en_short[0] += en_subshort[i];
            }

            for i in 0..9 {
                let chunk = &pf[(i * 64)..((i + 1) * 64)];
                let mut p = 1.0_f32;
                for &v in chunk {
                    let av = v.abs();
                    if p < av {
                        p = av;
                    }
                }
                self.last_en_subshort[chn][i] = p;
                en_subshort[i + 3] = p;
                en_short[1 + i / 3] += p;

                let ref_prev = en_subshort[i + 1];
                let ratio = if p > ref_prev {
                    p / ref_prev
                } else if ref_prev > p * 10.0 {
                    ref_prev / (p * 10.0)
                } else {
                    0.0
                };
                attack_intensity[i + 3] = ratio;
            }

            for i in 0..3 {
                let enn =
                    en_subshort[i * 3 + 3] + en_subshort[i * 3 + 4] + en_subshort[i * 3 + 5];
                let mut factor = 1.0_f32;
                if en_subshort[i * 3 + 5] * 6.0 < enn {
                    factor *= 0.5;
                    if en_subshort[i * 3 + 4] * 6.0 < enn {
                        factor *= 0.5;
                    }
                }
                sub_short_factor[chn][i] = factor;
            }

            let thre = self.attack_threshold[chn];
            for (i, &att) in attack_intensity.iter().enumerate() {
                if ns_attacks[chn][i / 3] == 0 && att > thre {
                    ns_attacks[chn][i / 3] = ((i % 3) as i32) + 1;
                }
            }

            for i in 1..4 {
                let u = en_short[i - 1];
                let v = en_short[i];
                let m = u.max(v);
                if m < 40_000.0 && u < 1.7 * v && v < 1.7 * u {
                    if i == 1 && ns_attacks[chn][0] <= ns_attacks[chn][i] {
                        ns_attacks[chn][0] = 0;
                    }
                    ns_attacks[chn][i] = 0;
                }
            }

            if ns_attacks[chn][0] <= self.last_attacks[chn] {
                ns_attacks[chn][0] = 0;
            }

            if self.last_attacks[chn] == 3
                || (ns_attacks[chn][0]
                    + ns_attacks[chn][1]
                    + ns_attacks[chn][2]
                    + ns_attacks[chn][3])
                    != 0
            {
                ns_uselong = false;
                if ns_attacks[chn][1] != 0 && ns_attacks[chn][0] != 0 {
                    ns_attacks[chn][1] = 0;
                }
                if ns_attacks[chn][2] != 0 && ns_attacks[chn][1] != 0 {
                    ns_attacks[chn][2] = 0;
                }
                if ns_attacks[chn][3] != 0 && ns_attacks[chn][2] != 0 {
                    ns_attacks[chn][3] = 0;
                }
            }

            if chn < 2 {
                uselongblock[chn] = ns_uselong;
            } else if !ns_uselong {
                uselongblock[0] = false;
                uselongblock[1] = false;
            }

            energy_out[chn] = self.tot_ener[chn];
        }
    }

    fn compute_block_type(&self, uselongblock: &mut [bool; 2]) {
        if self.tuning.short_blocks == ShortBlockPolicy::Coupled
            && self.channels_out == 2
            && !(uselongblock[0] && uselongblock[1])
        {
            uselongblock[0] = false;
            uselongblock[1] = false;
        }
        for flag in uselongblock.iter_mut().take(self.channels_out) {
            match self.tuning.short_blocks {
                ShortBlockPolicy::Dispensed => *flag = true,
                ShortBlockPolicy::Forced => *flag = false,
                ShortBlockPolicy::Coupled | ShortBlockPolicy::Allowed => {}
            }
        }
    }

    fn compute_masking_l(
        &mut self,
        fftenergy: &[f32; HBLKSIZE],
        eb_l: &mut [f32; CBANDS],
        thr: &mut [f32; CBANDS],
        chn: usize,
    ) {
        let mut max = [0.0_f32; CBANDS];
        let mut avg = [0.0_f32; CBANDS];
        let mut mask_idx_l = [0_usize; CBANDS + 2];

        calc_energy(&self.l, fftenergy, eb_l, &mut max, &mut avg);
        calc_mask_index(&self.l, &max, &avg, &mut mask_idx_l);

        let mut k = 0usize;
        for b in 0..self.l.npart {
            let masking_lower = self.l.masking_lower[b] * self.tuning.quant_masking_lower;
            let mut kk = self.l.s3ind[b][0];
            let last = self.l.s3ind[b][1];
            let delta = TAB_MASK_ADD_DELTA[mask_idx_l[b]];

            let mut dd = mask_idx_l[kk];
            let mut dd_n = 1usize;
            let mut ecb = self.l.s3[k] * eb_l[kk] * MASK_TAB[mask_idx_l[kk]];
            k += 1;
            kk += 1;
            while kk <= last {
                dd += mask_idx_l[kk];
                dd_n += 1;
                let x = self.l.s3[k] * eb_l[kk] * MASK_TAB[mask_idx_l[kk]];
                ecb = vbrpsy_mask_add(ecb, x, (kk as i32) - (b as i32), delta);
                k += 1;
                kk += 1;
            }
            let dd_avg = ((1 + 2 * dd) / (2 * dd_n)).min(MASK_TAB.len() - 1);
            let avg_mask = MASK_TAB[dd_avg] * 0.5;
            ecb *= avg_mask;

            if self.blocktype_old[chn & 1] == SHORT_TYPE {
                let ecb_limit = RPELEV * self.nb_l1[chn][b];
                if ecb_limit > 0.0 {
                    thr[b] = ecb.min(ecb_limit);
                } else {
                    thr[b] = ecb.min(eb_l[b] * NS_PREECHO_ATT2);
                }
            } else {
                let mut ecb_limit_2 = RPELEV2 * self.nb_l2[chn][b];
                let mut ecb_limit_1 = RPELEV * self.nb_l1[chn][b];
                if ecb_limit_2 <= 0.0 {
                    ecb_limit_2 = ecb;
                }
                if ecb_limit_1 <= 0.0 {
                    ecb_limit_1 = ecb;
                }
                let ecb_limit = if self.blocktype_old[chn & 1] == NORM_TYPE {
                    ecb_limit_1.min(ecb_limit_2)
                } else {
                    ecb_limit_1
                };
                thr[b] = ecb.min(ecb_limit);
            }

            self.nb_l2[chn][b] = self.nb_l1[chn][b];
            self.nb_l1[chn][b] = ecb;

            let cap = max[b] * self.l.minval[b] * avg_mask;
            if thr[b] > cap {
                thr[b] = cap;
            }
            if masking_lower > 1.0 {
                thr[b] *= masking_lower;
            }
            if thr[b] > eb_l[b] {
                thr[b] = eb_l[b];
            }
            if masking_lower < 1.0 {
                thr[b] *= masking_lower;
            }
        }
        for b in self.l.npart..CBANDS {
            eb_l[b] = 0.0;
            thr[b] = 0.0;
        }
    }

    fn compute_masking_s(
        &mut self,
        fftenergy_s: &[f32; HBLKSIZE_S],
        eb: &mut [f32; CBANDS],
        thr: &mut [f32; CBANDS],
        chn: usize,
    ) {
        let mut max = [0.0_f32; CBANDS];
        let mut avg = [0.0_f32; CBANDS];
        let mut mask_idx_s = [0_usize; CBANDS];

        calc_energy(&self.s, fftenergy_s, eb, &mut max, &mut avg);
        calc_mask_index(&self.s, &max, &avg, &mut mask_idx_s);

        let mut j = 0usize;
        for b in 0..self.s.npart {
            let mut kk = self.s.s3ind[b][0];
            let last = self.s.s3ind[b][1];
            let delta = TAB_MASK_ADD_DELTA[mask_idx_s[b]];
            let masking_lower = self.s.masking_lower[b] * self.tuning.quant_masking_lower;

            let mut dd = mask_idx_s[kk];
            let mut dd_n = 1usize;
            let mut ecb = self.s.s3[j] * eb[kk] * MASK_TAB[mask_idx_s[kk]];
            j += 1;
            kk += 1;
            while kk <= last {
                dd += mask_idx_s[kk];
                dd_n += 1;
                let x = self.s.s3[j] * eb[kk] * MASK_TAB[mask_idx_s[kk]];
                ecb = vbrpsy_mask_add(ecb, x, (kk as i32) - (b as i32), delta);
                j += 1;
                kk += 1;
            }
            let dd_avg = ((1 + 2 * dd) / (2 * dd_n)).min(MASK_TAB.len() - 1);
            let avg_mask = MASK_TAB[dd_avg] * 0.5;
            ecb *= avg_mask;

            thr[b] = ecb;
            self.nb_s2[chn][b] = self.nb_s1[chn][b];
            self.nb_s1[chn][b] = ecb;

            let cap = max[b] * self.s.minval[b] * avg_mask;
            if thr[b] > cap {
                thr[b] = cap;
            }
            if masking_lower > 1.0 {
                thr[b] *= masking_lower;
            }
            if thr[b] > eb[b] {
                thr[b] = eb[b];
            }
            if masking_lower < 1.0 {
                thr[b] *= masking_lower;
            }
        }
        for b in self.s.npart..CBANDS {
            eb[b] = 0.0;
            thr[b] = 0.0;
        }
    }
}

#[inline]
fn ns_interp(x: f32, y: f32, r: f32) -> f32 {
    if r >= 1.0 {
        return x;
    }
    if r <= 0.0 {
        return y;
    }
    if y > 0.0 {
        return (x / y).powf(r) * y;
    }
    0.0
}

fn psycho_loudness_approx(energy: &[f32; HBLKSIZE], eql_w: &[f32; BLKSIZE / 2]) -> f32 {
    let mut loudness_power = 0.0_f32;
    for i in 0..(BLKSIZE / 2) {
        loudness_power += energy[i] * eql_w[i];
    }
    loudness_power * VO_SCALE
}

#[inline]
fn vbrpsy_mask_add(mut m1: f32, mut m2: f32, b: i32, delta: i32) -> f32 {
    if m1 < 0.0 {
        m1 = 0.0;
    }
    if m2 < 0.0 {
        m2 = 0.0;
    }
    if m1 <= 0.0 {
        return m2;
    }
    if m2 <= 0.0 {
        return m1;
    }
    let ratio = if m2 > m1 { m2 / m1 } else { m1 / m2 };
    if b.abs() <= delta {
        if ratio >= MA_MAX_I1 {
            return m1 + m2;
        }
        let i = ((ratio.log10() * 16.0) as usize).min(MASK_ADD_TABLE2.len() - 1);
        return (m1 + m2) * MASK_ADD_TABLE2[i];
    }
    if ratio < MA_MAX_I2 {
        return m1 + m2;
    }
    m1.max(m2)
}

fn calc_energy(
    gd: &PsyCb2Sb,
    fftenergy: &[f32],
    eb: &mut [f32; CBANDS],
    max: &mut [f32; CBANDS],
    avg: &mut [f32; CBANDS],
) {
    let mut j = 0usize;
    for b in 0..gd.npart {
        let mut ebb = 0.0_f32;
        let mut m = 0.0_f32;
        for _ in 0..gd.numlines[b] {
            let el = fftenergy[j];
            ebb += el;
            if m < el {
                m = el;
            }
            j += 1;
        }
        eb[b] = ebb;
        max[b] = m;
        avg[b] = ebb * gd.rnumlines[b];
    }
}

fn calc_mask_index(
    gd: &PsyCb2Sb,
    max: &[f32; CBANDS],
    avg: &[f32; CBANDS],
    mask_idx: &mut [usize],
) {
    let last_tab = MASK_TAB.len() - 1;
    if gd.npart < 2 {
        if gd.npart == 1 {
            mask_idx[0] = 0;
        }
        return;
    }

    let a0 = avg[0] + avg[1];
    if a0 > 0.0 {
        let m = max[0].max(max[1]);
        let denom = a0 * ((gd.numlines[0] + gd.numlines[1] - 1) as f32);
        let k = ((20.0 * (m * 2.0 - a0) / denom).max(0.0) as usize).min(last_tab);
        mask_idx[0] = k;
    } else {
        mask_idx[0] = 0;
    }

    for b in 1..(gd.npart - 1) {
        let a = avg[b - 1] + avg[b] + avg[b + 1];
        if a > 0.0 {
            let m = max[b - 1].max(max[b]).max(max[b + 1]);
            let lines = gd.numlines[b - 1] + gd.numlines[b] + gd.numlines[b + 1] - 1;
            let k = ((20.0 * (m * 3.0 - a) / (a * (lines as f32))).max(0.0) as usize).min(last_tab);
            mask_idx[b] = k;
        } else {
            mask_idx[b] = 0;
        }
    }

    let last = gd.npart - 1;
    let al = avg[last - 1] + avg[last];
    if al > 0.0 {
        let m = max[last - 1].max(max[last]);
        let lines = gd.numlines[last - 1] + gd.numlines[last] - 1;
        let k = ((20.0 * (m * 2.0 - al) / (al * (lines as f32))).max(0.0) as usize).min(last_tab);
        mask_idx[last] = k;
    } else {
        mask_idx[last] = 0;
    }
}

fn convert_partition2scalefac(
    gd: &PsyCb2Sb,
    eb: &[f32; CBANDS],
    thr: &[f32; CBANDS],
    enn_out: &mut [f32],
    thm_out: &mut [f32],
) {
    let n = gd.n_sb;
    let npart = gd.npart;
    let mut enn = 0.0_f32;
    let mut thmm = 0.0_f32;
    let mut sb = 0usize;
    let mut b = 0usize;

    while sb < n {
        let bo_sb = gd.bo[sb];
        let b_lim = bo_sb.min(npart);
        while b < b_lim {
            enn += eb[b];
            thmm += thr[b];
            b += 1;
        }
        if b >= npart {
            enn_out[sb] = enn;
            thm_out[sb] = thmm;
            sb += 1;
            break;
        }
        let w_curr = gd.bo_weight[sb];
        let w_next = 1.0 - w_curr;
        enn += w_curr * eb[b];
        thmm += w_curr * thr[b];
        enn_out[sb] = enn;
        thm_out[sb] = thmm;
        enn = w_next * eb[b];
        thmm = w_next * thr[b];
        b += 1;
        sb += 1;
    }
    while sb < n {
        enn_out[sb] = 0.0;
        thm_out[sb] = 0.0;
        sb += 1;
    }
}

fn compute_ms_thresholds(
    eb: &[[f32; CBANDS]; 4],
    thr: &mut [[f32; CBANDS]; 4],
    cb_mld: &[f32; CBANDS],
    ath_cb: &[f32; CBANDS],
    athlower: f32,
    msfix: f32,
    n: usize,
) {
    let msfix2 = msfix * 2.0;
    for b in 0..n {
        let eb_m = eb[2][b];
        let eb_s = eb[3][b];
        let thm_l = thr[0][b];
        let thm_r = thr[1][b];
        let mut thm_m = thr[2][b];
        let mut thm_s = thr[3][b];

        let (mut rmid, mut rside) = if thm_l <= 1.58 * thm_r && thm_r <= 1.58 * thm_l {
            let mld_m = cb_mld[b] * eb_s;
            let mld_s = cb_mld[b] * eb_m;
            let tmp_m = thm_s.min(mld_m);
            let tmp_s = thm_m.min(mld_s);
            (thm_m.max(tmp_m), thm_s.max(tmp_s))
        } else {
            (thm_m, thm_s)
        };

        if msfix > 0.0 {
            let ath = ath_cb[b] * athlower;
            let thm_lr = thm_l.max(ath).min(thm_r.max(ath));
            thm_m = rmid.max(ath);
            thm_s = rside.max(ath);
            let thm_ms = thm_m + thm_s;
            if thm_ms > 0.0 && (thm_lr * msfix2) < thm_ms {
                let f = thm_lr * msfix2 / thm_ms;
                thm_m *= f;
                thm_s *= f;
            }
            rmid = thm_m.min(rmid);
            rside = thm_s.min(rside);
        }

        if rmid > eb_m {
            rmid = eb_m;
        }
        if rside > eb_s {
            rside = eb_s;
        }
        thr[2][b] = rmid;
        thr[3][b] = rside;
    }
}

fn pecalc_s(mr: &PsyRatio, masking_lower: f32) -> f32 {
    let mut pe_s = 1236.28_f32 / 4.0;
    for (sb, &coef) in REGCOEF_S.iter().enumerate() {
        for sblock in 0..3 {
            let thm = mr.thm.s[sb][sblock];
            if thm > 0.0 {
                let x = thm * masking_lower;
                let en = mr.en.s[sb][sblock];
                if en > x {
                    if en > x * 1.0e10 {
                        pe_s += coef * (10.0 * LOG10_LN);
                    } else {
                        pe_s += coef * (en / x).log10();
                    }
                }
            }
        }
    }
    pe_s
}

fn pecalc_l(mr: &PsyRatio, masking_lower: f32) -> f32 {
    let mut pe_l = 1124.23_f32 / 4.0;
    for (sb, &coef) in REGCOEF_L.iter().enumerate() {
        let thm = mr.thm.l[sb];
        if thm > 0.0 {
            let x = thm * masking_lower;
            let en = mr.en.l[sb];
            if en > x {
                if en > x * 1.0e10 {
                    pe_l += coef * (10.0 * LOG10_LN);
                } else {
                    pe_l += coef * (en / x).log10();
                }
            }
        }
    }
    pe_l
}

fn s3_func(bark: f32) -> f32 {
    let mut tempx = f64::from(bark);
    if tempx >= 0.0 {
        tempx *= 3.0;
    } else {
        tempx *= 1.5;
    }

    let x = if (0.5..=2.5).contains(&tempx) {
        let temp = tempx - 0.5;
        8.0 * (temp * temp - 2.0 * temp)
    } else {
        0.0
    };
    tempx += 0.474;
    let tempy = 15.811_389 + 7.5 * tempx - 17.5 * (1.0 + tempx * tempx).sqrt();
    if tempy <= -60.0 {
        return 0.0;
    }
    (((x + tempy) * LN_TO_LOG10).exp() / 0.660_919_3) as f32
}

fn stereo_demask(freq_hz: f64) -> f32 {
    let mut arg = f64::from(freq2bark(freq_hz as f32));
    arg = arg.min(15.5) / 15.5;
    10.0_f64.powf(1.25 * (1.0 - (PI * arg).cos()) - 2.5) as f32
}

fn init_numline(
    gd: &mut PsyCb2Sb,
    sfreq_hz: f32,
    fft_size: usize,
    mdct_size: usize,
    sbmax: usize,
    scalepos: &[usize],
) {
    let mut b_frq = [0.0_f32; CBANDS + 1];
    let mdct_freq_frac = sfreq_hz / (2.0 * (mdct_size as f32));
    let deltafreq = (fft_size as f32) / (2.0 * (mdct_size as f32));
    let mut partition = [0_usize; HBLKSIZE];
    let sfreq = sfreq_hz / (fft_size as f32);

    let mut j = 0usize;
    let mut ni = 0usize;
    let mut end_i = 0usize;

    for i in 0..CBANDS {
        let bark1 = freq2bark(sfreq * (j as f32));
        b_frq[i] = sfreq * (j as f32);

        let mut j2 = j;
        while freq2bark(sfreq * (j2 as f32)) - bark1 < DELBARK && j2 <= fft_size / 2 {
            j2 += 1;
        }

        let nl = j2 - j;
        gd.numlines[i] = nl;
        gd.rnumlines[i] = if nl > 0 { 1.0 / (nl as f32) } else { 0.0 };
        ni = i + 1;

        while j < j2 {
            partition[j] = i;
            j += 1;
        }
        if j > fft_size / 2 {
            j = fft_size / 2;
            end_i = i + 1;
            break;
        }
        end_i = i + 1;
    }
    b_frq[end_i] = sfreq * (j as f32);

    gd.n_sb = sbmax;
    gd.npart = ni;

    j = 0;
    for i in 0..gd.npart {
        let nl = gd.numlines[i];
        let freq = f64::from(sfreq) * ((j + nl / 2) as f64);
        gd.mld_cb[i] = stereo_demask(freq);
        j += nl;
    }
    for i in gd.npart..CBANDS {
        gd.mld_cb[i] = 1.0;
    }

    for sfb in 0..sbmax {
        let start = scalepos[sfb];
        let end = scalepos[sfb + 1];

        let i1_f = (0.5 + deltafreq * ((start as f32) - 0.5)).floor();
        let i1 = if i1_f < 0.0 { 0usize } else { i1_f as usize };
        let i2_f = (0.5 + deltafreq * ((end as f32) - 0.5)).floor();
        let i2 = (if i2_f < 0.0 { 0usize } else { i2_f as usize }).min(fft_size / 2);

        let bo = partition[i2];
        gd.bm[sfb] = (partition[i1] + partition[i2]) / 2;
        gd.bo[sfb] = bo;

        let f_tmp = mdct_freq_frac * (end as f32);
        let denom = b_frq[bo + 1] - b_frq[bo];
        let bo_w = if denom > 0.0 {
            ((f_tmp - b_frq[bo]) / denom).clamp(0.0, 1.0)
        } else {
            0.0
        };
        gd.bo_weight[sfb] = bo_w;
        gd.mld[sfb] = stereo_demask(f64::from(mdct_freq_frac * (start as f32)));
    }
}

fn compute_bark_values(
    gd: &PsyCb2Sb,
    sfreq_hz: f32,
    fft_size: usize,
    bval: &mut [f32; CBANDS],
    bval_width: &mut [f32; CBANDS],
) {
    let sfreq = sfreq_hz / (fft_size as f32);
    let mut j = 0usize;
    for k in 0..gd.npart {
        let w = gd.numlines[k];
        let bark1 = freq2bark(sfreq * (j as f32));
        let bark2 = freq2bark(sfreq * ((j + w - 1) as f32));
        bval[k] = 0.5 * (bark1 + bark2);

        let bw1 = freq2bark(sfreq * ((j as f32) - 0.5));
        let bw2 = freq2bark(sfreq * ((j + w) as f32 - 0.5));
        bval_width[k] = bw2 - bw1;
        j += w;
    }
}

fn init_s3_values(
    s3_flat: &mut Vec<f32>,
    s3ind: &mut [[usize; 2]; CBANDS],
    npart: usize,
    bval: &[f32; CBANDS],
    bval_width: &[f32; CBANDS],
    norm: &[f32; CBANDS],
) {
    let mut s3 = [[0.0_f32; CBANDS]; CBANDS];
    for i in 0..npart {
        for j in 0..npart {
            let v = s3_func(bval[i] - bval[j]) * bval_width[j];
            s3[i][j] = v * norm[i];
        }
    }

    let mut total_nonzero = 0usize;
    for i in 0..npart {
        let mut first = npart;
        for (j, &val) in s3[i].iter().enumerate().take(npart) {
            if val > 0.0 {
                first = j;
                break;
            }
        }
        if first == npart {
            first = i;
        }
        s3ind[i][0] = first;

        let mut last = 0usize;
        for j in (1..npart).rev() {
            if s3[i][j] > 0.0 {
                last = j;
                break;
            }
        }
        if last < first {
            last = first;
        }
        s3ind[i][1] = last;
        total_nonzero += last - first + 1;
    }

    s3_flat.clear();
    s3_flat.reserve_exact(total_nonzero);
    for i in 0..npart {
        for j in s3ind[i][0]..=s3ind[i][1] {
            s3_flat.push(s3[i][j]);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_48khz_psy() -> PsyModel {
        let sfb = ScalefacBand::for_sample_rate(48_000).expect("48 kHz valid");
        let tuning = PsyTuning::from_config(RateMode::Cbr { kbps: 192 }, ChannelMode::JointStereo);
        PsyModel::new(48_000, ChannelMode::JointStereo, 2, &sfb, tuning)
    }

    #[test]
    fn bark_partitions_cover_exact_513_long_and_129_short_fht_bins() {
        for &sr in &[48_000_u32, 44_100, 32_000, 24_000, 22_050, 16_000, 12_000, 11_025, 8_000] {
            let sfb = ScalefacBand::for_sample_rate(sr).expect("supported sample rate");
            let gr = if sr >= 32_000 { 2 } else { 1 };
            let tuning = PsyTuning::from_config(RateMode::Vbr { quality: 2 }, ChannelMode::JointStereo);
            let psy = PsyModel::new(sr, ChannelMode::JointStereo, gr, &sfb, tuning);

            let sum_l: usize = psy.l.numlines[..psy.l.npart].iter().sum();
            let sum_s: usize = psy.s.numlines[..psy.s.npart].iter().sum();
            assert_eq!(sum_l, HBLKSIZE, "long FHT partition sum mismatch at {sr} Hz");
            assert_eq!(sum_s, HBLKSIZE_S, "short FHT partition sum mismatch at {sr} Hz");
            assert!(psy.l.bo[SBMAX_L - 1] <= psy.l.npart);
            assert!(psy.s.bo[SBMAX_S - 1] <= psy.s.npart);
            assert!(!psy.l.s3.is_empty());
            assert!(!psy.s.s3.is_empty());
        }
    }

    #[test]
    fn nspsytune_assigns_higher_perceptual_entropy_to_pure_tone_than_flat_noise() {
        let mut psy_tone = make_48khz_psy();
        let mut psy_noise = make_48khz_psy();

        // Generate 1 kHz pure sine vs deterministic pseudo-random white noise of equal RMS
        let mut tone = [0.0_f32; BLKSIZE];
        let mut noise = [0.0_f32; BLKSIZE];
        let mut lcg = 0x1234_5678_u32;
        let mut sum_sq_tone = 0.0_f64;
        let mut sum_sq_noise = 0.0_f64;

        for i in 0..BLKSIZE {
            let s = (2.0 * PI * 1000.0 * (i as f64) / 48_000.0).sin() * 16_000.0;
            tone[i] = s as f32;
            sum_sq_tone += s * s;

            lcg = lcg.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            let u = ((lcg >> 8) as f64 / ((1u32 << 24) as f64)) * 2.0 - 1.0;
            noise[i] = u as f32;
            sum_sq_noise += u * u;
        }
        let scale = (sum_sq_tone / sum_sq_noise).sqrt() as f32;
        for v in &mut noise {
            *v *= scale;
        }

        // Prime 2 granules so the 1-granule lookahead returns steady-state masking ratios
        let _ = psy_tone.analyze_granule(0, &tone, &tone);
        let _ = psy_tone.analyze_granule(1, &tone, &tone);
        let res_tone = psy_tone.analyze_granule(0, &tone, &tone);

        let _ = psy_noise.analyze_granule(0, &noise, &noise);
        let _ = psy_noise.analyze_granule(1, &noise, &noise);
        let res_noise = psy_noise.analyze_granule(0, &noise, &noise);

        // In the 1 kHz band (sfb 5..8 at 48 kHz), a pure tone has lower self-masking ratio (thm/en)
        // than broadband noise because tonal maskers mask less than noise maskers (TMN > NMT).
        let mut tone_min_ratio = f32::MAX;
        let mut noise_avg_ratio = 0.0_f32;
        let mut noise_bands = 0usize;
        for sb in 3..18 {
            if res_tone.masking_lr[0].en.l[sb] > 1.0e5 {
                let r = res_tone.masking_lr[0].thm.l[sb] / res_tone.masking_lr[0].en.l[sb];
                tone_min_ratio = tone_min_ratio.min(r);
            }
            if res_noise.masking_lr[0].en.l[sb] > 1.0e5 {
                noise_avg_ratio +=
                    res_noise.masking_lr[0].thm.l[sb] / res_noise.masking_lr[0].en.l[sb];
                noise_bands += 1;
            }
        }
        noise_avg_ratio /= noise_bands as f32;
        assert!(
            tone_min_ratio < noise_avg_ratio,
            "expected tonal band thm/en ({tone_min_ratio}) < broadband noise thm/en ({noise_avg_ratio})"
        );
    }

    #[test]
    fn sharp_transient_triggers_start_then_short_then_stop_block_sequence() {
        let mut psy = make_48khz_psy();
        let silence = [0.0_f32; BLKSIZE];

        // Steady quiet granules -> NORM_TYPE
        let g0 = psy.analyze_granule(0, &silence, &silence);
        assert_eq!(g0.block_type, [NORM_TYPE, NORM_TYPE]);

        // Sharp percussive transient burst inside the attack-detection window (samples 600..750)
        let mut attack = [0.0_f32; BLKSIZE];
        for (i, slot) in attack.iter_mut().enumerate().skip(600).take(150) {
            *slot = if i % 2 == 0 { 28_000.0 } else { -28_000.0 };
        }

        // Because L3psycho_anal_vbr delays output by 1 granule so the previous granule can transition
        // smoothly to START_TYPE before the attack granule uses SHORT_TYPE:
        let g_start = psy.analyze_granule(1, &attack, &attack);
        assert_eq!(g_start.block_type, [START_TYPE, START_TYPE]);

        // Returning to silence emits SHORT_TYPE for the attack granule, then STOP_TYPE, then NORM_TYPE!
        let g_short = psy.analyze_granule(0, &silence, &silence);
        assert_eq!(g_short.block_type, [SHORT_TYPE, SHORT_TYPE]);

        let g_stop = psy.analyze_granule(1, &silence, &silence);
        assert_eq!(g_stop.block_type, [STOP_TYPE, STOP_TYPE]);

        let g_norm = psy.analyze_granule(0, &silence, &silence);
        assert_eq!(g_norm.block_type, [NORM_TYPE, NORM_TYPE]);
    }

    #[test]
    fn joint_stereo_selects_ms_mode_on_correlated_signal() {
        let mut psy = make_48khz_psy();
        let mut left = [0.0_f32; BLKSIZE];
        let mut right = [0.0_f32; BLKSIZE];
        for i in 0..BLKSIZE {
            let mid = (2.0 * PI * 1000.0 * (i as f64) / 48_000.0).sin() * 14_000.0;
            let side = (2.0 * PI * 2000.0 * (i as f64) / 48_000.0).sin() * 800.0;
            left[i] = (mid + side) as f32;
            right[i] = (mid - side) as f32;
        }

        // Prime 1 frame
        let _ = psy.analyze_granule(0, &left, &right);
        let _ = psy.analyze_granule(1, &left, &right);

        let g0 = psy.analyze_granule(0, &left, &right);
        let g1 = psy.analyze_granule(1, &left, &right);
        assert_eq!(psy.decide_ms_mode(&[g0, g1]), MPG_MD_MS_LR);
        assert!(g0.ms_ener_ratio < 0.05);
    }
}
