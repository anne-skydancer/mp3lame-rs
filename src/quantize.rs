// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `quantize_pvt.c` and `quantize.c`: psychoacoustic threshold projection (`calc_xmin`),
// band distortion (`calc_noise`), Mid/Side MDCT rotation, inner binary step-size search, outer noise-shaping
// loop, and CBR / ABR frame iteration loops.

use std::f64::consts::SQRT_2;

use crate::MpegVersion;
use crate::frame::{GranuleInfo, PsyRatio, SideInfo};
use crate::huffman::{
    CalcNoiseData, CalcNoiseResult, HuffmanTables, best_huffman_divide, best_scalefac_store,
    count_bits, noquant_count_bits, scale_bitcount,
};
use crate::psymodel::PsyTuning;
use crate::reservoir::Reservoir;
use crate::tables::{
    AthTables, BITRATE_TABLE, MAX_BITS_PER_CHANNEL, MAX_BITS_PER_GRANULE, MPG_MD_MS_LR,
    NR_OF_SFB_BLOCK, PRETAB, Q_MAX, Q_MAX2, QuantTables, SBMAX_L, SBMAX_S, SBPSY_L, SBPSY_S,
    SFBMAX, SHORT_TYPE, ScalefacBand,
};

const DBL_EPSILON_F32: f32 = 2.220_446e-16;

/// Algorithm quality flags derived from `EncoderConfig::quality` (`lame.c:lame_init_qval`).
#[derive(Debug, Clone, Copy)]
pub struct QuantQualityConfig {
    /// Noise shaping level (`0` = disabled, `1` = standard, `2` = allow `scalefac_scale = 1`).
    pub noise_shaping: u8,
    /// Substep shaping bitmask (`2` = pseudohalf rounding at `q <= 2`, `1` = small-spectrum truncation).
    pub substep_shaping: u8,
    /// Band amplification strategy (`0` = ISO `> 1`, `1` = `sqrt(max)`, `2` = single worst band, `3` = 2-pass refine).
    pub noise_shaping_amp: u8,
    /// Enable short-block `subblock_gain` search.
    pub subblock_gain: bool,
    /// `0` = fast table divide, `1` = `best_huffman_divide` at end, `2` = inside inner loop.
    pub use_best_huffman: u8,
    /// `-1` = fast VBR guess (`q >= 7`), `0` = early-stop outer loop, `1` = exhaustive (`q == 0`).
    pub full_outer_loop: i8,
    /// Distortion comparison mode (`9` = LAME `over_SSD` default).
    pub quant_comp: u8,
    /// Short-block distortion comparison mode (`9` = LAME `over_SSD` default).
    pub quant_comp_short: u8,
    /// Include `sfb21` / `sfb12` in psychoacoustic distortion loop (`sfb21_extra`).
    pub sfb21_extra: bool,
    /// Apply temporal masking decay across the 3 short sub-blocks in `calc_xmin`.
    pub use_temporal_masking_effect: bool,
    /// ATH fixpoint in dB (`0.0` -> LAME `94.82444863` default, or `93.3..=100.0` in VBR).
    pub ath_fixpoint: f32,
}

impl QuantQualityConfig {
    /// Maps `(quality, tuning, is_vbr)` to LAME's internal quantizer flags (`lame_init_qval`).
    pub fn from_quality(quality: u8, tuning: &PsyTuning, is_vbr: bool) -> Self {
        let noise_shaping_base = if tuning.sfscale || is_vbr { 2 } else { 1 };
        let (
            noise_shaping,
            substep_shaping,
            noise_shaping_amp,
            subblock_gain,
            use_best_huffman,
            full_outer_loop,
        ) = match quality {
            0 => (noise_shaping_base, 2, 2, true, 1, 1),
            1 => (noise_shaping_base, 2, 2, true, 1, 0),
            2 => (noise_shaping_base, 2, 1, true, 1, 0),
            3 => (noise_shaping_base, 0, 1, true, 1, 0),
            4 => (noise_shaping_base, 0, 0, true, 1, 0),
            5 | 6 => (noise_shaping_base, 0, 0, true, 0, 0),
            7 | 8 => (0, 0, 0, true, 0, if is_vbr { -1 } else { 0 }),
            _ => (0, 0, 0, false, 0, 0),
        };

        let ath_fixpoint = if is_vbr {
            match tuning.vbr_q {
                0 => 100.0,
                1 => 98.0,
                2 => 97.0,
                3 => 96.0,
                4 => 95.0,
                5 => 94.2,
                6 => 93.9,
                7 => 93.6,
                _ => 93.3,
            }
        } else {
            0.0
        };

        Self {
            noise_shaping,
            substep_shaping,
            noise_shaping_amp,
            subblock_gain,
            use_best_huffman,
            full_outer_loop,
            quant_comp: 9,
            quant_comp_short: 9,
            sfb21_extra: false,
            use_temporal_masking_effect: true,
            ath_fixpoint,
        }
    }
}

/// Persistent quantizer state and lookup tables (`sv_qnt`).
#[derive(Debug, Clone)]
pub struct Quantizer {
    /// Precalculated `pow43`, `adj43`, `pow20`, `ipow20`, `longfact`, `shortfact`.
    pub qt: QuantTables,
    /// Precalculated Huffman `bv_scf[576]` region dividers.
    pub htab: HuffmanTables,
    /// Active quality configuration.
    pub qcfg: QuantQualityConfig,
    /// Previous frame's starting `global_gain` per channel (`OldValue[2]`).
    pub old_value: [i32; 2],
    /// Initial binary-search step size per channel (`CurrentStep[2]`).
    pub current_step: [i32; 2],
    /// Per-band `pseudohalf` substep flags (`pseudohalf[SFBMAX]`).
    pub pseudohalf: [bool; SFBMAX],
    /// Sample rate in Hz.
    pub sample_rate_hz: u32,
    /// MPEG version (`Mpeg1`, `Mpeg2`, `Mpeg2_5`).
    pub version: MpegVersion,
    /// Number of output channels (`1` or `2`).
    pub channels_out: usize,
    /// Number of granules per frame (`1` or `2`).
    pub mode_gr: usize,
    /// Temporal masking decay factor from `PsyModel`.
    pub psy_decay: f32,
    /// Minimum allowed VBR/ABR bitrate index (`1..=14`).
    pub vbr_min_bitrate_index: usize,
    /// Maximum allowed VBR/ABR bitrate index (`14` for MPEG-1/2, `8` for MPEG-2.5).
    pub vbr_max_bitrate_index: usize,
}

impl Quantizer {
    /// Constructs a new `Quantizer` matching LAME's `iteration_init`.
    pub fn new(
        version: MpegVersion,
        sample_rate_hz: u32,
        channels_out: usize,
        sfb: &ScalefacBand,
        qcfg: QuantQualityConfig,
        psy_decay: f32,
    ) -> Self {
        let mode_gr = version.granules_per_frame();
        let vbr_max_bitrate_index = if version == MpegVersion::Mpeg2_5 {
            8
        } else {
            14
        };
        // LAME default min VBR/ABR index: 128 kbps isn't forced unless specified; LAME defaults to index 1 (32 kbps MPEG-1, 8 kbps MPEG-2/2.5).
        let vbr_min_bitrate_index = 1;

        Self {
            qt: QuantTables::new(),
            htab: HuffmanTables::new(sfb),
            qcfg,
            old_value: [180, 180],
            current_step: [4, 4],
            pseudohalf: [false; SFBMAX],
            sample_rate_hz,
            version,
            channels_out,
            mode_gr,
            psy_decay,
            vbr_min_bitrate_index,
            vbr_max_bitrate_index,
        }
    }

    /// Allocates per-channel target bits for granule `gr` based on Perceptual Entropy (`quantize_pvt.c:on_pe`).
    pub fn on_pe(
        &mut self,
        resv: &Reservoir,
        pe: &[[f32; 2]; 2],
        targ_bits: &mut [i32; 2],
        mean_bits: i32,
        gr: usize,
        cbr_second_granule: bool,
    ) -> i32 {
        let (tbits, extra_bits) =
            resv.max_bits(mean_bits, cbr_second_granule, &mut self.qcfg.substep_shaping);
        let max_bits = (tbits + extra_bits).min(MAX_BITS_PER_GRANULE);

        let mut add_bits = [0_i32; 2];
        let mut bits = 0_i32;
        for ch in 0..self.channels_out {
            targ_bits[ch] = MAX_BITS_PER_CHANNEL.min(tbits / (self.channels_out as i32));
            let mut add =
                (((targ_bits[ch] as f32) * pe[gr][ch] / 700.0) as i32) - targ_bits[ch];
            if add > (mean_bits * 3) / 4 {
                add = (mean_bits * 3) / 4;
            }
            if add < 0 {
                add = 0;
            }
            if add + targ_bits[ch] > MAX_BITS_PER_CHANNEL {
                add = (MAX_BITS_PER_CHANNEL - targ_bits[ch]).max(0);
            }
            add_bits[ch] = add;
            bits += add;
        }

        if bits > extra_bits && bits > 0 {
            for slot in add_bits.iter_mut().take(self.channels_out) {
                *slot = (extra_bits * (*slot)) / bits;
            }
        }

        for ch in 0..self.channels_out {
            targ_bits[ch] += add_bits[ch];
        }

        let total: i32 = targ_bits[..self.channels_out].iter().sum();
        if total > MAX_BITS_PER_GRANULE {
            for slot in targ_bits.iter_mut().take(self.channels_out) {
                *slot = ((*slot) * MAX_BITS_PER_GRANULE) / total;
            }
        }

        max_bits
    }

    /// Initializes `cod_info` scale-factor widths, windows, and short-block spectral reordering (`init_outer_loop`).
    pub fn init_outer_loop(&self, sfb: &ScalefacBand, cod_info: &mut GranuleInfo) {
        cod_info.part2_3_length = 0;
        cod_info.big_values = 0;
        cod_info.count1 = 0;
        cod_info.global_gain = 210;
        cod_info.scalefac_compress = 0;
        cod_info.table_select = [0; 3];
        cod_info.subblock_gain = [0; 4];
        cod_info.region0_count = 0;
        cod_info.region1_count = 0;
        cod_info.preflag = 0;
        cod_info.scalefac_scale = 0;
        cod_info.count1table_select = 0;
        cod_info.part2_length = 0;

        if self.sample_rate_hz <= 8000 {
            cod_info.sfb_lmax = 17;
            cod_info.sfb_smin = 9;
            cod_info.psy_lmax = 17;
        } else {
            cod_info.sfb_lmax = SBPSY_L;
            cod_info.sfb_smin = SBPSY_S;
            cod_info.psy_lmax = if self.qcfg.sfb21_extra {
                SBMAX_L
            } else {
                SBPSY_L
            };
        }
        cod_info.psymax = cod_info.psy_lmax;
        cod_info.sfbmax = cod_info.sfb_lmax;
        cod_info.sfbdivide = 11;

        for band in 0..SBMAX_L {
            cod_info.width[band] = sfb.l[band + 1] - sfb.l[band];
            cod_info.window[band] = 3; // indexes `subblock_gain[3] == 0`
        }

        if cod_info.block_type == SHORT_TYPE {
            cod_info.sfb_smin = 0;
            cod_info.sfb_lmax = 0;
            if cod_info.mixed_block_flag != 0 {
                cod_info.sfb_smin = 3;
                cod_info.sfb_lmax = self.mode_gr * 2 + 4;
            }
            if self.sample_rate_hz <= 8000 {
                cod_info.psymax = cod_info.sfb_lmax + 3 * (9 - cod_info.sfb_smin);
                cod_info.sfbmax = cod_info.sfb_lmax + 3 * (9 - cod_info.sfb_smin);
            } else {
                let top_s = if self.qcfg.sfb21_extra {
                    SBMAX_S
                } else {
                    SBPSY_S
                };
                cod_info.psymax = cod_info.sfb_lmax + 3 * (top_s - cod_info.sfb_smin);
                cod_info.sfbmax = cod_info.sfb_lmax + 3 * (SBPSY_S - cod_info.sfb_smin);
            }
            cod_info.sfbdivide = cod_info.sfbmax - 18;
            cod_info.psy_lmax = cod_info.sfb_lmax;

            // Re-order short-block MDCT lines from `[3*freq + win]` into `[sfb][win][freq]`
            let ixwork = cod_info.xr;
            let mut dst = sfb.l[cod_info.sfb_lmax];
            for band in cod_info.sfb_smin..SBMAX_S {
                let start = sfb.s[band];
                let end = sfb.s[band + 1];
                for window in 0..3 {
                    for line in start..end {
                        cod_info.xr[dst] = ixwork[3 * line + window];
                        dst += 1;
                    }
                }
            }

            let mut j = cod_info.sfb_lmax;
            for band in cod_info.sfb_smin..SBMAX_S {
                let w = sfb.s[band + 1] - sfb.s[band];
                cod_info.width[j] = w;
                cod_info.width[j + 1] = w;
                cod_info.width[j + 2] = w;
                cod_info.window[j] = 0;
                cod_info.window[j + 1] = 1;
                cod_info.window[j + 2] = 2;
                j += 3;
            }
        }

        cod_info.count1bits = 0;
        cod_info.sfb_partition_table = NR_OF_SFB_BLOCK[0][0];
        cod_info.slen = [0; 4];
        cod_info.max_nonzero_coeff = 575;
        cod_info.scalefac = [0; SFBMAX];
    }

    /// Computes `xrpow[i] = |xr[i]|^(3/4)`, returning `false` if the granule is digital silence (`init_xrpow`).
    pub fn init_xrpow(&mut self, cod_info: &mut GranuleInfo, xrpow: &mut [f32; 576]) -> bool {
        let upper = cod_info.max_nonzero_coeff.min(575);
        cod_info.xrpow_max = 0.0;
        xrpow[upper..576].fill(0.0);

        let mut sum = 0.0_f32;
        for i in 0..=upper {
            let tmp = cod_info.xr[i].abs();
            sum += tmp;
            let p = (tmp * tmp.sqrt()).sqrt();
            xrpow[i] = p;
            if p > cod_info.xrpow_max {
                cod_info.xrpow_max = p;
            }
        }

        if sum > 1.0e-20 {
            let flag = (self.qcfg.substep_shaping & 2) != 0;
            for slot in self.pseudohalf.iter_mut().take(cod_info.psymax) {
                *slot = flag;
            }
            true
        } else {
            cod_info.l3_enc.fill(0);
            false
        }
    }

    /// Computes allowed quantization distortion `l3_xmin[0..psymax]` and returns count of bands above ATH (`calc_xmin`).
    pub fn calc_xmin(
        &self,
        sfb: &ScalefacBand,
        ath: &AthTables,
        ath_adjust_factor: f32,
        ratio: &PsyRatio,
        cod_info: &mut GranuleInfo,
        l3_xmin: &mut [f32; SFBMAX],
    ) -> usize {
        let mut j = 0usize;
        let mut ath_over = 0usize;
        let mut out_idx = 0usize;

        for gsfb in 0..cod_info.psy_lmax {
            let mut xmin = ath_adjust(
                ath_adjust_factor,
                ath.l[gsfb],
                ath.floor_db,
                self.qcfg.ath_fixpoint,
            );
            xmin *= self.qt.longfact[gsfb];

            let width = cod_info.width[gsfb];
            let rh1 = xmin / (width as f32);
            let mut rh2 = DBL_EPSILON_F32;
            let mut en0 = 0.0_f32;
            for _ in 0..width {
                let xa = cod_info.xr[j];
                j += 1;
                let x2 = xa * xa;
                en0 += x2;
                rh2 += if x2 < rh1 { x2 } else { rh1 };
            }
            if en0 > xmin {
                ath_over += 1;
            }

            xmin = if en0 < xmin {
                en0
            } else if rh2 < xmin {
                xmin
            } else {
                rh2
            };

            let e = ratio.en.l[gsfb];
            if e > 1.0e-12 {
                let x = en0 * ratio.thm.l[gsfb] / e * self.qt.longfact[gsfb];
                if xmin < x {
                    xmin = x;
                }
            }
            xmin = xmin.max(DBL_EPSILON_F32);
            cod_info.energy_above_cutoff[gsfb] = en0 > xmin + 1.0e-14;
            l3_xmin[out_idx] = xmin;
            out_idx += 1;
        }

        // Highest non-zero spectral coefficient
        let mut max_nonzero = 0usize;
        for k in (1..576).rev() {
            if cod_info.xr[k].abs() > 1.0e-12 {
                max_nonzero = k;
                break;
            }
        }
        if cod_info.block_type != SHORT_TYPE {
            max_nonzero |= 1;
        } else {
            max_nonzero = (max_nonzero / 6) * 6 + 5;
        }

        if !self.qcfg.sfb21_extra && self.sample_rate_hz < 44_000 {
            let sfb_l = if self.sample_rate_hz <= 8000 { 17 } else { 21 };
            let sfb_s = if self.sample_rate_hz <= 8000 { 9 } else { 12 };
            let limit = if cod_info.block_type != SHORT_TYPE {
                sfb.l[sfb_l] - 1
            } else {
                3 * sfb.s[sfb_s] - 1
            };
            if max_nonzero > limit {
                max_nonzero = limit;
            }
        }
        cod_info.max_nonzero_coeff = max_nonzero;

        let mut gsfb = cod_info.psy_lmax;
        let mut band_s = cod_info.sfb_smin;
        while gsfb < cod_info.psymax {
            let mut tmp_ath = ath_adjust(
                ath_adjust_factor,
                ath.s[band_s],
                ath.floor_db,
                self.qcfg.ath_fixpoint,
            );
            tmp_ath *= self.qt.shortfact[band_s];

            let width = cod_info.width[gsfb];
            for b in 0..3 {
                let rh1 = tmp_ath / (width as f32);
                let mut rh2 = DBL_EPSILON_F32;
                let mut en0 = 0.0_f32;
                for _ in 0..width {
                    let xa = cod_info.xr[j];
                    j += 1;
                    let x2 = xa * xa;
                    en0 += x2;
                    rh2 += if x2 < rh1 { x2 } else { rh1 };
                }
                if en0 > tmp_ath {
                    ath_over += 1;
                }

                let mut xmin = if en0 < tmp_ath {
                    en0
                } else if rh2 < tmp_ath {
                    tmp_ath
                } else {
                    rh2
                };

                let e = ratio.en.s[band_s][b];
                if e > 1.0e-12 {
                    let x = en0 * ratio.thm.s[band_s][b] / e * self.qt.shortfact[band_s];
                    if xmin < x {
                        xmin = x;
                    }
                }
                xmin = xmin.max(DBL_EPSILON_F32);
                cod_info.energy_above_cutoff[gsfb + b] = en0 > xmin + 1.0e-14;
                l3_xmin[out_idx] = xmin;
                out_idx += 1;
            }

            if self.qcfg.use_temporal_masking_effect {
                let base = out_idx - 3;
                if l3_xmin[base] > l3_xmin[base + 1] {
                    l3_xmin[base + 1] += (l3_xmin[base] - l3_xmin[base + 1]) * self.psy_decay;
                }
                if l3_xmin[base + 1] > l3_xmin[base + 2] {
                    l3_xmin[base + 2] += (l3_xmin[base + 1] - l3_xmin[base + 2]) * self.psy_decay;
                }
            }

            band_s += 1;
            gsfb += 3;
        }

        ath_over
    }

    /// Evaluates per-band quantization distortion against `l3_xmin` (`quantize_pvt.c:calc_noise`).
    pub fn calc_noise(
        &self,
        cod_info: &GranuleInfo,
        l3_xmin: &[f32; SFBMAX],
        distort: &mut [f32; SFBMAX],
        res: &mut CalcNoiseResult,
        mut prev_noise: Option<&mut CalcNoiseData>,
    ) -> usize {
        let mut over = 0usize;
        let mut over_noise_db = 0.0_f32;
        let mut tot_noise_db = 0.0_f32;
        let mut max_noise = -20.0_f32;
        let mut j = 0usize;
        res.over_ssd = 0;

        for sfb in 0..cod_info.psymax {
            let pre = if cod_info.preflag != 0 && sfb < SBMAX_L {
                PRETAB[sfb]
            } else {
                0
            };
            let s = cod_info.global_gain
                - ((cod_info.scalefac[sfb] + pre) << (cod_info.scalefac_scale + 1))
                - cod_info.subblock_gain[cod_info.window[sfb]] * 8;
            let r_xmin = 1.0 / l3_xmin[sfb];

            let cached = match prev_noise.as_deref() {
                Some(pn) if pn.step[sfb] == s => Some((pn.noise[sfb], pn.noise_log[sfb])),
                _ => None,
            };

            let (distort_val, noise_db) = if let Some((cached_noise, cached_log)) = cached {
                j += cod_info.width[sfb];
                (r_xmin * cached_noise, cached_log)
            } else {
                let pow_idx = (s + (Q_MAX2 as i32)).clamp(0, (Q_MAX + Q_MAX2) as i32) as usize;
                let step = self.qt.pow20[pow_idx];
                let width = cod_info.width[sfb];
                let mut pairs = width >> 1;
                if j + width > cod_info.max_nonzero_coeff {
                    if cod_info.max_nonzero_coeff + 1 > j {
                        pairs = (cod_info.max_nonzero_coeff + 1 - j) >> 1;
                    } else {
                        pairs = 0;
                    }
                }

                let raw_noise = calc_noise_core(cod_info, &mut j, pairs, step, &self.qt.pow43);
                // Advance `j` past any skipped zero tail in this band so subsequent bands stay aligned!
                // Note: in C `calc_noise`, when `j + width > max_nonzero_coeff`, all subsequent bands
                // also have `j > max_nonzero_coeff` (`usefullsize <= 0 -> l = 0`), so advancing or leaving
                // `j` at `max_nonzero_coeff + 1` yields `pairs = 0` for all remaining bands identically.
                let d_val = r_xmin * raw_noise;
                let n_db = d_val.max(1.0e-20).log10();

                if let Some(pn) = prev_noise.as_deref_mut() {
                    pn.step[sfb] = s;
                    pn.noise[sfb] = raw_noise;
                    pn.noise_log[sfb] = n_db;
                }
                (d_val, n_db)
            };

            distort[sfb] = distort_val;
            if let Some(pn) = prev_noise.as_deref_mut() {
                pn.global_gain = cod_info.global_gain;
            }

            tot_noise_db += noise_db;
            if noise_db > 0.0 {
                let tmp = ((noise_db * 10.0 + 0.5) as i32).max(1);
                res.over_ssd += tmp * tmp;
                over += 1;
                over_noise_db += noise_db;
            }
            if noise_db > max_noise {
                max_noise = noise_db;
            }
        }

        res.over_count = over;
        res.tot_noise = tot_noise_db;
        res.over_noise = over_noise_db;
        res.max_noise = max_noise;
        over
    }

    fn bin_search_step_size(
        &mut self,
        sfb: &ScalefacBand,
        cod_info: &mut GranuleInfo,
        desired_rate: i32,
        ch: usize,
        xrpow: &[f32; 576],
    ) -> i32 {
        #[derive(PartialEq, Eq)]
        enum Dir {
            None,
            Up,
            Down,
        }

        let mut current_step = self.current_step[ch].max(1);
        let mut flag_gone_over = false;
        let start = self.old_value[ch].clamp(0, 255);
        let mut direction = Dir::None;
        cod_info.global_gain = start;
        let target = desired_rate - cod_info.part2_length;

        let mut n_bits;
        loop {
            n_bits = count_bits(
                sfb,
                &self.qt,
                &self.htab,
                self.qcfg.substep_shaping,
                &self.pseudohalf,
                self.qcfg.use_best_huffman,
                self.mode_gr,
                xrpow,
                cod_info,
                None,
            );

            if current_step == 1 || n_bits == target {
                break;
            }

            let step = if n_bits > target {
                if direction == Dir::Down {
                    flag_gone_over = true;
                }
                if flag_gone_over {
                    current_step /= 2;
                }
                direction = Dir::Up;
                current_step
            } else {
                if direction == Dir::Up {
                    flag_gone_over = true;
                }
                if flag_gone_over {
                    current_step /= 2;
                }
                direction = Dir::Down;
                -current_step
            };

            cod_info.global_gain += step;
            if cod_info.global_gain < 0 {
                cod_info.global_gain = 0;
                flag_gone_over = true;
            }
            if cod_info.global_gain > 255 {
                cod_info.global_gain = 255;
                flag_gone_over = true;
            }
        }

        while n_bits > target && cod_info.global_gain < 255 {
            cod_info.global_gain += 1;
            n_bits = count_bits(
                sfb,
                &self.qt,
                &self.htab,
                self.qcfg.substep_shaping,
                &self.pseudohalf,
                self.qcfg.use_best_huffman,
                self.mode_gr,
                xrpow,
                cod_info,
                None,
            );
        }

        self.current_step[ch] = if start - cod_info.global_gain >= 4 {
            4
        } else {
            2
        };
        self.old_value[ch] = cod_info.global_gain;
        cod_info.part2_3_length = n_bits;
        n_bits
    }

    fn amp_scalefac_bands(
        &mut self,
        cod_info: &mut GranuleInfo,
        distort: &[f32; SFBMAX],
        xrpow: &mut [f32; 576],
        refine: bool,
    ) {
        let ifqstep34: f32 = if cod_info.scalefac_scale == 0 {
            1.296_839_6 // 2^(0.75 * 0.5)
        } else {
            1.681_792_9 // 2^(0.75 * 1.0)
        };

        let mut trigger = 0.0_f32;
        for &d in distort.iter().take(cod_info.sfbmax) {
            if trigger < d {
                trigger = d;
            }
        }

        let mut amp_mode = self.qcfg.noise_shaping_amp;
        if amp_mode == 3 {
            amp_mode = if refine { 2 } else { 1 };
        }
        match amp_mode {
            2 => {}
            1 => {
                if trigger > 1.0 {
                    trigger = trigger.sqrt();
                } else {
                    trigger *= 0.95;
                }
            }
            _ => {
                if trigger > 1.0 {
                    trigger = 1.0;
                } else {
                    trigger *= 0.95;
                }
            }
        }

        let mut j = 0usize;
        for band in 0..cod_info.sfbmax {
            let width = cod_info.width[band];
            let start = j;
            j += width;
            if distort[band] < trigger {
                continue;
            }

            if (self.qcfg.substep_shaping & 2) != 0 {
                self.pseudohalf[band] = !self.pseudohalf[band];
                if !self.pseudohalf[band] && self.qcfg.noise_shaping_amp == 2 {
                    return;
                }
            }
            cod_info.scalefac[band] += 1;
            for slot in &mut xrpow[start..j] {
                *slot *= ifqstep34;
                if *slot > cod_info.xrpow_max {
                    cod_info.xrpow_max = *slot;
                }
            }

            if self.qcfg.noise_shaping_amp == 2 {
                return;
            }
        }
    }

    fn inc_subblock_gain(
        &self,
        sfb: &ScalefacBand,
        cod_info: &mut GranuleInfo,
        xrpow: &mut [f32; 576],
    ) -> bool {
        for band in 0..cod_info.sfb_lmax {
            if cod_info.scalefac[band] >= 16 {
                return true;
            }
        }

        for window in 0..3 {
            let mut s1 = 0_i32;
            let mut s2 = 0_i32;
            let mut band = cod_info.sfb_lmax + window;
            while band < cod_info.sfbdivide {
                if s1 < cod_info.scalefac[band] {
                    s1 = cod_info.scalefac[band];
                }
                band += 3;
            }
            while band < cod_info.sfbmax {
                if s2 < cod_info.scalefac[band] {
                    s2 = cod_info.scalefac[band];
                }
                band += 3;
            }

            if s1 < 16 && s2 < 8 {
                continue;
            }
            if cod_info.subblock_gain[window] >= 7 {
                return true;
            }

            cod_info.subblock_gain[window] += 1;
            let mut j = sfb.l[cod_info.sfb_lmax];
            band = cod_info.sfb_lmax + window;
            while band < cod_info.sfbmax {
                let width = cod_info.width[band];
                let s = cod_info.scalefac[band] - (4 >> cod_info.scalefac_scale);
                if s >= 0 {
                    cod_info.scalefac[band] = s;
                    j += width * 3;
                    band += 3;
                    continue;
                }

                cod_info.scalefac[band] = 0;
                let gain = (210 + (s << (cod_info.scalefac_scale + 1))).clamp(0, (Q_MAX - 1) as i32)
                    as usize;
                let amp = self.qt.ipow20[gain];
                j += width * (window + 1);
                for slot in &mut xrpow[(j - width)..j] {
                    *slot *= amp;
                    if *slot > cod_info.xrpow_max {
                        cod_info.xrpow_max = *slot;
                    }
                }
                j += width * (3 - window - 1);
                band += 3;
            }

            // Apply subblock_gain attenuation to `sfb12` (which has no individual scalefactor)
            if band < SFBMAX {
                let amp = self.qt.ipow20[202];
                let w12 = cod_info.width[band];
                j += w12 * (window + 1);
                for slot in &mut xrpow[(j - w12)..j] {
                    *slot *= amp;
                    if *slot > cod_info.xrpow_max {
                        cod_info.xrpow_max = *slot;
                    }
                }
            }
        }
        false
    }

    fn balance_noise(
        &mut self,
        sfb: &ScalefacBand,
        cod_info: &mut GranuleInfo,
        distort: &[f32; SFBMAX],
        xrpow: &mut [f32; 576],
        refine: bool,
    ) -> bool {
        self.amp_scalefac_bands(cod_info, distort, xrpow, refine);

        if loop_break(cod_info) {
            return false;
        }

        let mut overflow = scale_bitcount(self.mode_gr, cod_info);
        if !overflow {
            return true;
        }

        if self.qcfg.noise_shaping > 1 {
            self.pseudohalf = [false; SFBMAX];
            if cod_info.scalefac_scale == 0 {
                inc_scalefac_scale(cod_info, xrpow);
                overflow = false;
            } else if cod_info.block_type == SHORT_TYPE && self.qcfg.subblock_gain {
                overflow =
                    self.inc_subblock_gain(sfb, cod_info, xrpow) || loop_break(cod_info);
            }
        }

        if !overflow {
            overflow = scale_bitcount(self.mode_gr, cod_info);
        }
        !overflow
    }

    fn truncate_small_spectrums(
        &self,
        sfb: &ScalefacBand,
        gi: &mut GranuleInfo,
        l3_xmin: &[f32; SFBMAX],
        work: &mut [f32; 576],
    ) {
        if ((self.qcfg.substep_shaping & 4) == 0 && gi.block_type == SHORT_TYPE)
            || (self.qcfg.substep_shaping & 0x80) != 0
        {
            return;
        }

        let mut distort = [0.0_f32; SFBMAX];
        let mut dummy = CalcNoiseResult::default();
        let _ = self.calc_noise(gi, l3_xmin, &mut distort, &mut dummy, None);

        for j in 0..576 {
            work[j] = if gi.l3_enc[j] != 0 {
                gi.xr[j].abs()
            } else {
                0.0
            };
        }

        let start_sfb = if gi.block_type == SHORT_TYPE { 6 } else { 8 };
        let mut j = 0usize;
        for band in 0..start_sfb {
            j += gi.width[band];
        }

        for band in start_sfb..gi.psymax {
            let width = gi.width[band];
            let band_start = j;
            j += width;
            if distort[band] >= 1.0 || width == 0 {
                continue;
            }

            work[band_start..j].sort_by(|a, b| a.total_cmp(b));
            if work[j - 1] == 0.0 {
                continue;
            }

            let mut allowed_noise = (1.0 - distort[band]) * l3_xmin[band];
            let mut trunc_thre = 0.0_f32;
            let mut start = 0usize;
            while start < width {
                let val = work[band_start + start];
                let mut nsame = 1usize;
                while start + nsame < width && work[band_start + start + nsame] == val {
                    nsame += 1;
                }
                let noise = val * val * (nsame as f32);
                if allowed_noise < noise {
                    if start != 0 {
                        trunc_thre = work[band_start + start - 1];
                    }
                    break;
                }
                allowed_noise -= noise;
                start += nsame;
            }
            if trunc_thre == 0.0 {
                continue;
            }

            for k in band_start..j {
                if gi.xr[k].abs() <= trunc_thre {
                    gi.l3_enc[k] = 0;
                }
            }
        }

        gi.part2_3_length = noquant_count_bits(
            sfb,
            &self.htab,
            self.qcfg.use_best_huffman,
            self.mode_gr,
            gi,
            None,
        );
    }

    /// Runs LAME's two-loop rate-distortion noise-shaping `outer_loop`, returning final `over_count`.
    pub fn outer_loop(
        &mut self,
        sfb: &ScalefacBand,
        cod_info: &mut GranuleInfo,
        l3_xmin: &[f32; SFBMAX],
        xrpow: &mut [f32; 576],
        ch: usize,
        targ_bits: i32,
        is_vbr: bool,
    ) -> usize {
        let _ = self.bin_search_step_size(sfb, cod_info, targ_bits, ch, xrpow);
        if self.qcfg.noise_shaping == 0 {
            return 100;
        }

        let mut prev_noise = CalcNoiseData::default();
        let mut distort = [0.0_f32; SFBMAX];
        let mut best_noise_info = CalcNoiseResult::default();
        let _ = self.calc_noise(
            cod_info,
            l3_xmin,
            &mut distort,
            &mut best_noise_info,
            Some(&mut prev_noise),
        );
        best_noise_info.bits = cod_info.part2_3_length;

        let mut cod_info_w = cod_info.clone();
        let mut save_xrpow = *xrpow;
        let mut best_part2_3_length = 9_999_999_i32;
        let mut end_of_search = false;
        let mut refine = false;
        let mut best_ggain_pass1 = 0_i32;
        let mut age = 0usize;

        while !end_of_search {
            loop {
                let search_limit = if (self.qcfg.substep_shaping & 2) != 0 {
                    20
                } else {
                    3
                };

                if self.qcfg.sfb21_extra {
                    if distort[cod_info_w.sfbmax] > 1.0 {
                        break;
                    }
                    if cod_info_w.block_type == SHORT_TYPE
                        && (distort[cod_info_w.sfbmax + 1] > 1.0
                            || distort[cod_info_w.sfbmax + 2] > 1.0)
                    {
                        break;
                    }
                }

                if !self.balance_noise(sfb, &mut cod_info_w, &distort, xrpow, refine) {
                    break;
                }
                let maxggain = if cod_info_w.scalefac_scale != 0 {
                    254
                } else {
                    255
                };

                let huff_bits = targ_bits - cod_info_w.part2_length;
                if huff_bits <= 0 {
                    break;
                }

                loop {
                    cod_info_w.part2_3_length = count_bits(
                        sfb,
                        &self.qt,
                        &self.htab,
                        self.qcfg.substep_shaping,
                        &self.pseudohalf,
                        self.qcfg.use_best_huffman,
                        self.mode_gr,
                        xrpow,
                        &mut cod_info_w,
                        Some(&mut prev_noise),
                    );
                    if cod_info_w.part2_3_length <= huff_bits || cod_info_w.global_gain > maxggain {
                        break;
                    }
                    cod_info_w.global_gain += 1;
                }
                if cod_info_w.global_gain > maxggain {
                    break;
                }

                if best_noise_info.over_count == 0 {
                    while cod_info_w.part2_3_length > best_part2_3_length
                        && cod_info_w.global_gain <= maxggain
                    {
                        cod_info_w.global_gain += 1;
                        if cod_info_w.global_gain > maxggain {
                            break;
                        }
                        cod_info_w.part2_3_length = count_bits(
                            sfb,
                            &self.qt,
                            &self.htab,
                            self.qcfg.substep_shaping,
                            &self.pseudohalf,
                            self.qcfg.use_best_huffman,
                            self.mode_gr,
                            xrpow,
                            &mut cod_info_w,
                            Some(&mut prev_noise),
                        );
                    }
                    if cod_info_w.global_gain > maxggain {
                        break;
                    }
                }

                let mut noise_info = CalcNoiseResult::default();
                let _ = self.calc_noise(
                    &cod_info_w,
                    l3_xmin,
                    &mut distort,
                    &mut noise_info,
                    Some(&mut prev_noise),
                );
                noise_info.bits = cod_info_w.part2_3_length;

                let comp_mode = if cod_info.block_type != SHORT_TYPE {
                    self.qcfg.quant_comp
                } else {
                    self.qcfg.quant_comp_short
                };

                if quant_compare(
                    comp_mode,
                    &best_noise_info,
                    &mut noise_info,
                    &cod_info_w,
                    &distort,
                ) {
                    best_part2_3_length = cod_info_w.part2_3_length;
                    best_noise_info = noise_info;
                    *cod_info = cod_info_w.clone();
                    age = 0;
                    save_xrpow = *xrpow;
                } else if self.qcfg.full_outer_loop == 0 {
                    age += 1;
                    if age > search_limit && best_noise_info.over_count == 0 {
                        break;
                    }
                    if self.qcfg.noise_shaping_amp == 3 && refine && age > 30 {
                        break;
                    }
                    if self.qcfg.noise_shaping_amp == 3
                        && refine
                        && (cod_info_w.global_gain - best_ggain_pass1) > 15
                    {
                        break;
                    }
                }

                if cod_info_w.global_gain + (cod_info_w.scalefac_scale as i32) >= 255 {
                    break;
                }
            }

            if self.qcfg.noise_shaping_amp == 3 {
                if !refine {
                    cod_info_w = cod_info.clone();
                    *xrpow = save_xrpow;
                    age = 0;
                    best_ggain_pass1 = cod_info_w.global_gain;
                    refine = true;
                } else {
                    end_of_search = true;
                }
            } else {
                end_of_search = true;
            }
        }

        if is_vbr {
            *xrpow = save_xrpow;
        } else if (self.qcfg.substep_shaping & 1) != 0 {
            self.truncate_small_spectrums(sfb, cod_info, l3_xmin, xrpow);
        }

        best_noise_info.over_count
    }

    /// Finalizes `best_scalefac_store`, `best_huffman_divide`, and `resv.adjust` for one granule/channel (`iteration_finish_one`).
    pub fn iteration_finish_one(
        &self,
        sfb: &ScalefacBand,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        gr: usize,
        ch: usize,
    ) {
        best_scalefac_store(self.mode_gr, gr, ch, l3_side);
        if self.qcfg.use_best_huffman == 1 {
            best_huffman_divide(sfb, self.mode_gr, &mut l3_side.tt[gr][ch]);
        }
        resv.adjust(&l3_side.tt[gr][ch]);
    }

    /// Encodes one CBR frame across all granules and channels (`quantize.c:CBR_iteration_loop`).
    #[allow(clippy::too_many_arguments)]
    pub fn cbr_iteration_loop(
        &mut self,
        sfb: &ScalefacBand,
        ath: &AthTables,
        ath_adjust_factor: f32,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        bitrate_index: usize,
        padding: bool,
        mode_ext: u8,
        pe: &[[f32; 2]; 2],
        ms_ener_ratio: &[f32; 2],
        ratio: &[[PsyRatio; 2]; 2],
    ) {
        let (_full_bits, mean_bits) = resv.frame_begin(bitrate_index, padding, l3_side);
        let mut l3_xmin = [0.0_f32; SFBMAX];
        let mut xrpow = [0.0_f32; 576];

        for gr in 0..self.mode_gr {
            let mut targ_bits = [0_i32; 2];
            let max_bits = self.on_pe(resv, pe, &mut targ_bits, mean_bits, gr, gr != 0);

            if mode_ext == MPG_MD_MS_LR {
                ms_convert(l3_side, gr);
                reduce_side(&mut targ_bits, ms_ener_ratio[gr], mean_bits, max_bits);
            }

            for ch in 0..self.channels_out {
                {
                    let cod_info = &mut l3_side.tt[gr][ch];
                    self.init_outer_loop(sfb, cod_info);
                    if self.init_xrpow(cod_info, &mut xrpow) {
                        let _ = self.calc_xmin(
                            sfb,
                            ath,
                            ath_adjust_factor,
                            &ratio[gr][ch],
                            cod_info,
                            &mut l3_xmin,
                        );
                        let _ = self.outer_loop(
                            sfb,
                            cod_info,
                            &l3_xmin,
                            &mut xrpow,
                            ch,
                            targ_bits[ch],
                            false,
                        );
                    }
                }
                self.iteration_finish_one(sfb, resv, l3_side, gr, ch);
            }
        }

        resv.frame_end(mean_bits, l3_side);
    }

    /// Encodes one ABR frame and returns the selected `bitrate_index` (`quantize.c:ABR_iteration_loop`).
    #[allow(clippy::too_many_arguments)]
    pub fn abr_iteration_loop(
        &mut self,
        sfb: &ScalefacBand,
        ath: &AthTables,
        ath_adjust_factor: f32,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        target_kbps: u16,
        padding: bool,
        mode_ext: u8,
        pe: &[[f32; 2]; 2],
        ms_ener_ratio: &[f32; 2],
        ratio: &[[PsyRatio; 2]; 2],
    ) -> usize {
        let mut targ_bits = [[0_i32; 2]; 2];
        let (analog_silence_bits, _max_frame_bits) = self.calc_abr_target_bits(
            resv,
            l3_side,
            target_kbps,
            padding,
            mode_ext,
            pe,
            ms_ener_ratio,
            &mut targ_bits,
        );

        let mut l3_xmin = [0.0_f32; SFBMAX];
        let mut xrpow = [0.0_f32; 576];

        for gr in 0..self.mode_gr {
            if mode_ext == MPG_MD_MS_LR {
                ms_convert(l3_side, gr);
            }
            for ch in 0..self.channels_out {
                {
                    let cod_info = &mut l3_side.tt[gr][ch];
                    self.init_outer_loop(sfb, cod_info);
                    if self.init_xrpow(cod_info, &mut xrpow) {
                        let ath_over = self.calc_xmin(
                            sfb,
                            ath,
                            ath_adjust_factor,
                            &ratio[gr][ch],
                            cod_info,
                            &mut l3_xmin,
                        );
                        if ath_over == 0 {
                            targ_bits[gr][ch] = analog_silence_bits;
                        }
                        let _ = self.outer_loop(
                            sfb,
                            cod_info,
                            &l3_xmin,
                            &mut xrpow,
                            ch,
                            targ_bits[gr][ch],
                            false,
                        );
                    }
                }
                self.iteration_finish_one(sfb, resv, l3_side, gr, ch);
            }
        }

        let mut chosen_index = self.vbr_min_bitrate_index;
        let mut mean_bits = 0;
        for idx in self.vbr_min_bitrate_index..=self.vbr_max_bitrate_index {
            chosen_index = idx;
            let (full_bits, mb) = resv.frame_begin(idx, padding, l3_side);
            mean_bits = mb;
            if full_bits >= 0 && resv.resv_size + mb * (self.mode_gr as i32) >= 0 {
                break;
            }
        }
        resv.frame_end(mean_bits, l3_side);
        chosen_index
    }

    #[allow(clippy::too_many_arguments)]
    fn calc_abr_target_bits(
        &self,
        resv: &mut Reservoir,
        l3_side: &mut SideInfo,
        target_kbps: u16,
        padding: bool,
        mode_ext: u8,
        pe: &[[f32; 2]; 2],
        ms_ener_ratio: &[f32; 2],
        targ_bits_out: &mut [[i32; 2]; 2],
    ) -> (i32, i32) {
        let framesize = 576 * self.mode_gr;
        let (max_frame_bits, _) =
            resv.frame_begin(self.vbr_max_bitrate_index, padding, l3_side);

        let min_frame_bits = resv.frame_bits(1, padding) - (resv.sideinfo_len as i32) * 8;
        let mut analog_silence_bits =
            min_frame_bits / ((self.mode_gr * self.channels_out) as i32);

        let mut mean_bits_f =
            (f64::from(target_kbps) * (framesize as f64) * 1000.0) / f64::from(self.sample_rate_hz);
        if (self.qcfg.substep_shaping & 1) != 0 {
            mean_bits_f *= 1.09;
        }
        let mut mean_bits = (mean_bits_f as i32) - (resv.sideinfo_len as i32) * 8;
        mean_bits /= (self.mode_gr * self.channels_out) as i32;
        mean_bits = mean_bits.max(0);

        let comp_ratio = (f64::from(self.sample_rate_hz) * 16.0 * (self.channels_out as f64))
            / (f64::from(target_kbps) * 1000.0);
        let res_factor =
            (0.93 + 0.07 * (11.0 - comp_ratio) / (11.0 - 5.5)).clamp(0.90, 1.00) as f32;

        let mut targ_bits = [[0_i32; 2]; 2];
        for gr in 0..self.mode_gr {
            let mut sum = 0_i32;
            for ch in 0..self.channels_out {
                let mut tb = (res_factor * (mean_bits as f32)) as i32;
                if pe[gr][ch] > 700.0 {
                    let mut add_bits = ((pe[gr][ch] - 700.0) / 1.4) as i32;
                    if l3_side.tt[gr][ch].block_type == SHORT_TYPE && add_bits < mean_bits / 2 {
                        add_bits = mean_bits / 2;
                    }
                    if add_bits > (mean_bits * 3) / 2 {
                        add_bits = (mean_bits * 3) / 2;
                    } else if add_bits < 0 {
                        add_bits = 0;
                    }
                    tb += add_bits;
                }
                tb = tb.min(MAX_BITS_PER_CHANNEL);
                targ_bits[gr][ch] = tb;
                sum += tb;
            }
            if sum > MAX_BITS_PER_GRANULE {
                for ch in 0..self.channels_out {
                    targ_bits[gr][ch] = (targ_bits[gr][ch] * MAX_BITS_PER_GRANULE) / sum;
                }
            }
        }

        if mode_ext == MPG_MD_MS_LR {
            for gr in 0..self.mode_gr {
                reduce_side(
                    &mut targ_bits[gr],
                    ms_ener_ratio[gr],
                    mean_bits * (self.channels_out as i32),
                    MAX_BITS_PER_GRANULE,
                );
            }
        }

        let mut totbits = 0_i32;
        for gr in 0..self.mode_gr {
            for ch in 0..self.channels_out {
                targ_bits[gr][ch] = targ_bits[gr][ch].min(MAX_BITS_PER_CHANNEL);
                totbits += targ_bits[gr][ch];
            }
        }

        if totbits > max_frame_bits && max_frame_bits > 0 {
            let act_totbits = totbits;
            for gr in 0..self.mode_gr {
                for ch in 0..self.channels_out {
                    targ_bits[gr][ch] = (targ_bits[gr][ch] * max_frame_bits) / act_totbits;
                }
            }
        }

        for gr in 0..self.mode_gr {
            for ch in 0..self.channels_out {
                let b = targ_bits[gr][ch];
                targ_bits_out[gr][ch] = b;
                if analog_silence_bits > b {
                    analog_silence_bits = b;
                }
            }
        }

        let _ = BITRATE_TABLE; // keep table link obvious
        (analog_silence_bits, max_frame_bits)
    }
}

/// Rotates `l3_side.tt[gr][0..2].xr` in place from Left/Right to Mid/Side (`quantize.c:ms_convert`).
pub fn ms_convert(l3_side: &mut SideInfo, gr: usize) {
    let scale = (SQRT_2 * 0.5) as f32;
    for i in 0..576 {
        let l = l3_side.tt[gr][0].xr[i];
        let r = l3_side.tt[gr][1].xr[i];
        l3_side.tt[gr][0].xr[i] = (l + r) * scale;
        l3_side.tt[gr][1].xr[i] = (l - r) * scale;
    }
}

/// Shifts side-channel bit budget toward Mid when `ms_ener_ratio < 0.5` (`quantize_pvt.c:reduce_side`).
pub fn reduce_side(targ_bits: &mut [i32; 2], ms_ener_ratio: f32, mean_bits: i32, max_bits: i32) {
    let fac = (0.33 * (0.5 - ms_ener_ratio) / 0.5).clamp(0.0, 0.5);
    let mut move_bits = (fac * 0.5 * ((targ_bits[0] + targ_bits[1]) as f32)) as i32;
    if move_bits > MAX_BITS_PER_CHANNEL - targ_bits[0] {
        move_bits = MAX_BITS_PER_CHANNEL - targ_bits[0];
    }
    if move_bits < 0 {
        move_bits = 0;
    }

    if targ_bits[1] >= 125 {
        if targ_bits[1] - move_bits > 125 {
            if targ_bits[0] < mean_bits {
                targ_bits[0] += move_bits;
            }
            targ_bits[1] -= move_bits;
        } else {
            targ_bits[0] += targ_bits[1] - 125;
            targ_bits[1] = 125;
        }
    }

    let sum = targ_bits[0] + targ_bits[1];
    if sum > max_bits && sum > 0 {
        targ_bits[0] = (max_bits * targ_bits[0]) / sum;
        targ_bits[1] = (max_bits * targ_bits[1]) / sum;
    }
}

/// Dynamic ATH shape adjustment preserving high-frequency floor (`quantize_pvt.c:athAdjust`).
pub fn ath_adjust(a: f32, x: f32, ath_floor: f32, ath_fixpoint: f32) -> f32 {
    let o = 90.308_73_f32;
    let p = if ath_fixpoint < 1.0 {
        94.824_45
    } else {
        ath_fixpoint
    };
    let mut u = x.max(1.0e-35).log10() * 10.0 - ath_floor;
    let v = a * a;
    let mut w = if v > 1.0e-20 {
        1.0 + v.log10() * (10.0 / o)
    } else {
        0.0
    };
    if w < 0.0 {
        w = 0.0;
    }
    u = u * w + ath_floor + o - p;
    10.0_f32.powf(0.1 * u)
}

fn calc_noise_core(
    cod_info: &GranuleInfo,
    startline: &mut usize,
    pairs: usize,
    step: f32,
    pow43: &[f32],
) -> f32 {
    let mut noise = 0.0_f32;
    let mut j = *startline;

    if j > cod_info.count1 {
        for _ in 0..pairs {
            let t0 = cod_info.xr[j];
            let t1 = cod_info.xr[j + 1];
            noise += t0 * t0 + t1 * t1;
            j += 2;
        }
    } else if j > cod_info.big_values {
        for _ in 0..pairs {
            let q0 = if cod_info.l3_enc[j] != 0 { step } else { 0.0 };
            let q1 = if cod_info.l3_enc[j + 1] != 0 {
                step
            } else {
                0.0
            };
            let t0 = cod_info.xr[j].abs() - q0;
            let t1 = cod_info.xr[j + 1].abs() - q1;
            noise += t0 * t0 + t1 * t1;
            j += 2;
        }
    } else {
        for _ in 0..pairs {
            let t0 = cod_info.xr[j].abs() - pow43[cod_info.l3_enc[j] as usize] * step;
            let t1 = cod_info.xr[j + 1].abs() - pow43[cod_info.l3_enc[j + 1] as usize] * step;
            noise += t0 * t0 + t1 * t1;
            j += 2;
        }
    }

    *startline = j;
    noise
}

#[inline]
fn loop_break(cod_info: &GranuleInfo) -> bool {
    for band in 0..cod_info.sfbmax {
        if cod_info.scalefac[band] + cod_info.subblock_gain[cod_info.window[band]] == 0 {
            return false;
        }
    }
    true
}

fn inc_scalefac_scale(cod_info: &mut GranuleInfo, xrpow: &mut [f32; 576]) {
    let ifqstep34: f32 = 1.296_839_6;
    let mut j = 0usize;
    for band in 0..cod_info.sfbmax {
        let width = cod_info.width[band];
        let mut s = cod_info.scalefac[band];
        if cod_info.preflag != 0 && band < SBMAX_L {
            s += PRETAB[band];
        }
        let start = j;
        j += width;
        if (s & 1) != 0 {
            s += 1;
            for slot in &mut xrpow[start..j] {
                *slot *= ifqstep34;
                if *slot > cod_info.xrpow_max {
                    cod_info.xrpow_max = *slot;
                }
            }
        }
        cod_info.scalefac[band] = s >> 1;
    }
    cod_info.preflag = 0;
    cod_info.scalefac_scale = 1;
}

fn quant_compare(
    quant_comp: u8,
    best: &CalcNoiseResult,
    calc: &mut CalcNoiseResult,
    gi: &GranuleInfo,
    distort: &[f32; SFBMAX],
) -> bool {
    let mut better = match quant_comp {
        0 => {
            calc.over_count < best.over_count
                || (calc.over_count == best.over_count && calc.over_noise < best.over_noise)
                || (calc.over_count == best.over_count
                    && (calc.over_noise - best.over_noise).abs() <= f32::EPSILON
                    && calc.tot_noise < best.tot_noise)
        }
        8 => {
            let mut klemm = 1.0e-37_f64;
            for &d in distort.iter().take(gi.psymax) {
                let df = f64::from(d);
                klemm += (0.368 + 0.632 * df * df * df).log10();
            }
            calc.max_noise = klemm.max(1.0e-20) as f32;
            calc.max_noise < best.max_noise
        }
        1 => calc.max_noise < best.max_noise,
        2 => calc.tot_noise < best.tot_noise,
        3 => calc.tot_noise < best.tot_noise && calc.max_noise < best.max_noise,
        5 => {
            calc.over_noise < best.over_noise
                || ((calc.over_noise - best.over_noise).abs() <= f32::EPSILON
                    && calc.tot_noise < best.tot_noise)
        }
        6 => {
            calc.over_noise < best.over_noise
                || ((calc.over_noise - best.over_noise).abs() <= f32::EPSILON
                    && (calc.max_noise < best.max_noise
                        || ((calc.max_noise - best.max_noise).abs() <= f32::EPSILON
                            && calc.tot_noise <= best.tot_noise)))
        }
        7 => calc.over_count < best.over_count || calc.over_noise < best.over_noise,
        _ => {
            if best.over_count > 0 {
                if calc.over_ssd == best.over_ssd {
                    calc.bits < best.bits
                } else {
                    calc.over_ssd < best.over_ssd
                }
            } else {
                calc.max_noise < 0.0
                    && (calc.max_noise * 10.0 + (calc.bits as f32))
                        <= (best.max_noise * 10.0 + (best.bits as f32))
            }
        }
    };

    if best.over_count == 0 {
        better = better && calc.bits < best.bits;
    }
    better
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::huffman::choose_table;
    use crate::mdct::MdctState;
    use crate::psymodel::{PsyModel, PsyTuning};
    use crate::reservoir::ReservoirConstraint;
    use crate::tables::FFTOFFSET;
    use crate::vbr::vbr_new_iteration_loop;
    use crate::{ChannelMode, RateMode};
    use std::f64::consts::PI;

    #[test]
    fn choose_table_handles_small_medium_table14_and_escape_ranges() {
        let mut bits = 0;
        assert_eq!(choose_table(&[0, 0, 0, 0], &mut bits), 0);
        assert_eq!(bits, 0);

        bits = 0;
        let t_small = choose_table(&[1, 0, 1, 1], &mut bits);
        assert_eq!(t_small, 1);
        assert!(bits > 0);

        // Max == 15 exercises tables 13, 14 (`T16_5_L`), and 15 without panic
        bits = 0;
        let t_15 = choose_table(&[15, 14, 15, 15, 0, 15], &mut bits);
        assert!((13..=15).contains(&t_15));
        assert!(bits > 0);

        // Max == 420 exercises ESC linbits tables (`16..=31`)
        bits = 0;
        let t_esc = choose_table(&[420, 12, 85, 3], &mut bits);
        assert!((16..=31).contains(&t_esc));
        assert!(bits > 0);
    }

    #[test]
    fn cbr_abr_and_vbr_loops_quantize_polyphonic_chord_within_iso_bit_bounds() {
        let sfb = ScalefacBand::for_sample_rate(48_000).unwrap();
        let mut pcm_l = vec![0.0_f32; 3000];
        let mut pcm_r = vec![0.0_f32; 3000];
        for i in 0..3000 {
            let t = (i as f64) / 48_000.0;
            let c4 = (2.0 * PI * 261.63 * t).sin();
            let e4 = (2.0 * PI * 329.63 * t).sin();
            let g4 = (2.0 * PI * 392.00 * t).sin();
            let c6 = 0.35 * (2.0 * PI * 1046.50 * t).sin();
            pcm_l[i] = ((c4 + e4 + g4 + c6) * 6500.0) as f32;
            pcm_r[i] = ((c4 + 0.9 * e4 + 1.1 * g4 - 0.2 * c6) * 6500.0) as f32;
        }

        for mode in [
            RateMode::Cbr { kbps: 192 },
            RateMode::Abr { target_kbps: 160 },
            RateMode::Vbr { quality: 2 },
        ] {
            let is_vbr = matches!(mode, RateMode::Vbr { .. });
            let tuning = PsyTuning::from_config(mode, ChannelMode::JointStereo);
            let ath = AthTables::compute(48_000, &sfb, tuning.ath_curve, tuning.ath_offset_db);
            let mut psy = PsyModel::new(48_000, ChannelMode::JointStereo, 2, &sfb, tuning);
            let qcfg = QuantQualityConfig::from_quality(2, &tuning, is_vbr);
            let mut qnt = Quantizer::new(MpegVersion::Mpeg1, 48_000, 2, &sfb, qcfg, psy.decay);
            let mut mdct = MdctState::new();
            let mut resv = Reservoir::new(
                MpegVersion::Mpeg1,
                48_000,
                36,
                false,
                ReservoirConstraint::Default,
            );
            let mut side = SideInfo::default();

            // Encode 2 frames so filterbank & psychoacoustic lookahead reach steady state
            for frame_idx in 0..2 {
                let base = frame_idx * 576;
                let g0 = psy.analyze_granule(
                    0,
                    &pcm_l[(base + 576 - FFTOFFSET)..],
                    &pcm_r[(base + 576 - FFTOFFSET)..],
                );
                let g1 = psy.analyze_granule(
                    1,
                    &pcm_l[(base + 1152 - FFTOFFSET)..],
                    &pcm_r[(base + 1152 - FFTOFFSET)..],
                );
                psy.adjust_ath();

                for ch in 0..2 {
                    side.tt[0][ch].block_type = g0.block_type[ch];
                    side.tt[0][ch].mixed_block_flag = 0;
                    side.tt[1][ch].block_type = g1.block_type[ch];
                    side.tt[1][ch].mixed_block_flag = 0;
                }

                mdct.mdct_sub48(&pcm_l[base..], &pcm_r[base..], 2, 2, &mut side);
                let mode_ext = psy.decide_ms_mode(&[g0, g1]);
                let (ratio, pe) = if mode_ext == MPG_MD_MS_LR {
                    ([g0.masking_ms, g1.masking_ms], [g0.pe_ms, g1.pe_ms])
                } else {
                    ([g0.masking_lr, g1.masking_lr], [g0.pe_lr, g1.pe_lr])
                };
                let ms_ratio = [g0.ms_ener_ratio, g1.ms_ener_ratio];

                let br_idx = match mode {
                    RateMode::Cbr { .. } => {
                        qnt.cbr_iteration_loop(
                            &sfb,
                            &ath,
                            psy.ath.adjust_factor,
                            &mut resv,
                            &mut side,
                            11, // 192 kbps
                            false,
                            mode_ext,
                            &pe,
                            &ms_ratio,
                            &ratio,
                        );
                        11
                    }
                    RateMode::Abr { target_kbps } => qnt.abr_iteration_loop(
                        &sfb,
                        &ath,
                        psy.ath.adjust_factor,
                        &mut resv,
                        &mut side,
                        target_kbps,
                        false,
                        mode_ext,
                        &pe,
                        &ms_ratio,
                        &ratio,
                    ),
                    RateMode::Vbr { .. } => vbr_new_iteration_loop(
                        &mut qnt,
                        &sfb,
                        &ath,
                        psy.ath.adjust_factor,
                        &mut resv,
                        &mut side,
                        false,
                        mode_ext,
                        &pe,
                        &ratio,
                    ),
                };

                assert!((1..=14).contains(&br_idx));
                assert!(resv.resv_size >= 0);
                assert_eq!(resv.resv_size % 8, 0);
                for gr in 0..2 {
                    for ch in 0..2 {
                        let tot = side.tt[gr][ch].part2_3_length + side.tt[gr][ch].part2_length;
                        assert!(tot <= MAX_BITS_PER_CHANNEL);
                    }
                }
            }

            let nonzero: usize = side.tt[1][0]
                .l3_enc
                .iter()
                .filter(|&&q| q > 0)
                .count();
            assert!(nonzero > 0, "expected non-zero quantized chord lines in {mode:?}");
        }
    }
}
