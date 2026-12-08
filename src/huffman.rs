// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `takehiro.c`: non-linear x^(3/4) quantization, optimal Huffman table
// & region selection, scale-factor bit-counting, and `scfsi` scale-factor sharing.

use crate::frame::{GranuleInfo, SideInfo};
use crate::tables::{
    HT, IXMAX_VAL, LARGE_BITS, LARGETBL, NORM_TYPE, NR_OF_SFB_BLOCK, PRETAB, QuantTables,
    SBMAX_L, SBPSY_L, SCALE_LONG, SCALE_MIXED, SCALE_SHORT, SCFSI_BAND, SFBMAX, SHORT_TYPE,
    SLEN1_TAB, SLEN2_TAB, ScalefacBand, T32_L, T33_L, TABLE23, TABLE56,
};

const SUBDV_TABLE: [(usize, usize); 23] = [
    (0, 0),
    (0, 0),
    (0, 0),
    (0, 0),
    (0, 0),
    (0, 1),
    (1, 1),
    (1, 1),
    (1, 2),
    (2, 2),
    (2, 3),
    (2, 3),
    (3, 4),
    (3, 4),
    (3, 4),
    (4, 5),
    (4, 5),
    (4, 6),
    (5, 6),
    (5, 6),
    (5, 7),
    (6, 7),
    (6, 7),
];

const HUF_TBL_NO_ESC: [usize; 15] = [1, 2, 5, 7, 7, 10, 10, 13, 13, 13, 13, 13, 13, 13, 13];

const SLEN1_N: [i32; 16] = [1, 1, 1, 1, 8, 2, 2, 2, 4, 4, 4, 8, 8, 8, 16, 16];
const SLEN2_N: [i32; 16] = [1, 2, 4, 8, 1, 2, 4, 8, 2, 4, 8, 2, 4, 8, 4, 8];

const MAX_RANGE_SFAC_TAB: [[i32; 4]; 6] = [
    [15, 15, 7, 7],
    [15, 15, 7, 0],
    [7, 3, 0, 0],
    [15, 31, 31, 0],
    [7, 7, 7, 0],
    [3, 3, 0, 0],
];

/// Distortion summary returned by `calc_noise` (`quantize_pvt.h:calc_noise_result`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CalcNoiseResult {
    /// Sum of quantization noise exceeding masking threshold (in log10 units).
    pub over_noise: f32,
    /// Sum of quantization noise across all active bands (in log10 units).
    pub tot_noise: f32,
    /// Peak band quantization noise relative to masking (in log10 units).
    pub max_noise: f32,
    /// Number of bands whose quantization noise exceeds masking.
    pub over_count: usize,
    /// Sum-of-squared-dB cost over distorted bands (`quant_comp == 9`).
    pub over_ssd: i32,
    /// Huffman `part3` bit count for this candidate.
    pub bits: i32,
}

/// Per-band step & noise cache accelerating repeated `count_bits`/`calc_noise` evaluations (`calc_noise_data`).
#[derive(Debug, Clone)]
pub struct CalcNoiseData {
    /// Cached `global_gain` from previous evaluation.
    pub global_gain: i32,
    /// Cached long-block `sfb` where `count1` (`<= 1`) begins.
    pub sfb_count1: usize,
    /// Cached effective step size per band (`0..39`).
    pub step: [i32; SFBMAX],
    /// Cached linear quantization error energy per band (`0..39`).
    pub noise: [f32; SFBMAX],
    /// Cached `log10(noise / xmin)` per band (`0..39`).
    pub noise_log: [f32; SFBMAX],
}

impl Default for CalcNoiseData {
    fn default() -> Self {
        Self {
            global_gain: -1,
            sfb_count1: 0,
            step: [-9999; SFBMAX],
            noise: [0.0; SFBMAX],
            noise_log: [-20.0; SFBMAX],
        }
    }
}

/// Precomputed Huffman region-division table (`sv_qnt.bv_scf[576]`, `takehiro.c:huffman_init`).
#[derive(Debug, Clone)]
pub struct HuffmanTables {
    /// Interleaved `(region0_count, region1_count)` pairs indexed by `big_values - 2` and `big_values - 1`.
    pub bv_scf: [usize; 576],
}

impl HuffmanTables {
    /// Builds `bv_scf` for the active sample rate's scale-factor band table (`huffman_init`).
    pub fn new(sfb: &ScalefacBand) -> Self {
        let mut bv_scf = [0_usize; 576];
        let mut i = 2usize;
        while i <= 576 {
            let mut scfb_anz = 0usize;
            while {
                scfb_anz += 1;
                sfb.l[scfb_anz] < i
            } {}

            let mut r0 = SUBDV_TABLE[scfb_anz].0 as isize;
            while r0 >= 0 && sfb.l[(r0 as usize) + 1] > i {
                r0 -= 1;
            }
            if r0 < 0 {
                r0 = SUBDV_TABLE[scfb_anz].0 as isize;
            }
            bv_scf[i - 2] = r0 as usize;

            let mut r1 = SUBDV_TABLE[scfb_anz].1 as isize;
            while r1 >= 0 && sfb.l[(r1 as usize) + bv_scf[i - 2] + 2] > i {
                r1 -= 1;
            }
            if r1 < 0 {
                r1 = SUBDV_TABLE[scfb_anz].1 as isize;
            }
            bv_scf[i - 1] = r1 as usize;

            i += 2;
        }
        Self { bv_scf }
    }
}

#[inline]
fn quantize_lines_xrpow_01(istep: f32, xr: &[f32], ix: &mut [i32]) {
    let compareval0 = (1.0 - 0.4054) / istep;
    for (x_slot, i_slot) in xr.iter().zip(ix.iter_mut()) {
        *i_slot = i32::from(compareval0 <= *x_slot);
    }
}

#[inline]
fn quantize_lines_xrpow(istep: f32, xr: &[f32], ix: &mut [i32], adj43: &[f32]) {
    for (&x_val, i_slot) in xr.iter().zip(ix.iter_mut()) {
        let x = x_val * istep;
        let rx = (x as usize).min(IXMAX_VAL);
        *i_slot = (x + adj43[rx]) as i32;
    }
}

/// Non-linear `|xr|^(3/4)` quantization across active scale-factor bands (`takehiro.c:quantize_xrpow`).
pub fn quantize_xrpow(
    xp: &[f32; 576],
    gi: &mut GranuleInfo,
    istep: f32,
    qt: &QuantTables,
    prev_noise: Option<&CalcNoiseData>,
) {
    let prev_data_use = match prev_noise {
        Some(pn) => gi.global_gain == pn.global_gain,
        None => false,
    };

    let sfbmax = if gi.block_type == SHORT_TYPE { 38 } else { 21 };
    let mut j = 0usize;
    let mut acc_start = 0usize;
    let mut accumulate = 0usize;
    let mut accumulate01 = 0usize;

    let mut sfb = 0usize;
    while sfb <= sfbmax {
        let mut step = -1_i32;
        if prev_data_use || gi.block_type == NORM_TYPE {
            let pre = if gi.preflag != 0 && sfb < SBMAX_L {
                PRETAB[sfb]
            } else {
                0
            };
            step = gi.global_gain
                - ((gi.scalefac[sfb] + pre) << (gi.scalefac_scale + 1))
                - gi.subblock_gain[gi.window[sfb]] * 8;
        }

        let reuse_band = match prev_noise {
            Some(pn) => prev_data_use && pn.step[sfb] == step,
            None => false,
        };

        if reuse_band {
            if accumulate > 0 {
                let end = acc_start + accumulate;
                quantize_lines_xrpow(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end], &qt.adj43);
                accumulate = 0;
            }
            if accumulate01 > 0 {
                let end = acc_start + accumulate01;
                quantize_lines_xrpow_01(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end]);
                accumulate01 = 0;
            }
        } else {
            let width = gi.width[sfb];
            let mut l = width;
            let mut stop_after = false;

            if j + width > gi.max_nonzero_coeff {
                if gi.max_nonzero_coeff + 1 >= j {
                    l = gi.max_nonzero_coeff + 1 - j;
                } else {
                    l = 0;
                }
                let zero_from = (gi.max_nonzero_coeff + 1).min(576);
                gi.l3_enc[zero_from..576].fill(0);
                stop_after = true;
            }

            if accumulate == 0 && accumulate01 == 0 {
                acc_start = j;
            }

            let use_01 = match prev_noise {
                Some(pn) => {
                    pn.sfb_count1 > 0
                        && sfb >= pn.sfb_count1
                        && pn.step[sfb] > 0
                        && step >= pn.step[sfb]
                }
                None => false,
            };

            if use_01 {
                if accumulate > 0 {
                    let end = acc_start + accumulate;
                    quantize_lines_xrpow(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end], &qt.adj43);
                    accumulate = 0;
                    acc_start = j;
                }
                accumulate01 += l;
            } else {
                if accumulate01 > 0 {
                    let end = acc_start + accumulate01;
                    quantize_lines_xrpow_01(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end]);
                    accumulate01 = 0;
                    acc_start = j;
                }
                accumulate += l;
            }

            if l == 0 {
                if accumulate01 > 0 {
                    let end = acc_start + accumulate01;
                    quantize_lines_xrpow_01(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end]);
                    accumulate01 = 0;
                }
                if accumulate > 0 {
                    let end = acc_start + accumulate;
                    quantize_lines_xrpow(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end], &qt.adj43);
                    accumulate = 0;
                }
                break;
            }

            if stop_after {
                break;
            }
        }

        j += gi.width[sfb];
        sfb += 1;
    }

    if accumulate > 0 {
        let end = acc_start + accumulate;
        quantize_lines_xrpow(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end], &qt.adj43);
    }
    if accumulate01 > 0 {
        let end = acc_start + accumulate01;
        quantize_lines_xrpow_01(istep, &xp[acc_start..end], &mut gi.l3_enc[acc_start..end]);
    }
}

/// Selects the optimal ISO Huffman codebook (`0..=31`) for `ix` and adds its bit cost to `*bits` (`choose_table_nonMMX`).
pub fn choose_table(ix: &[i32], bits: &mut i32) -> usize {
    debug_assert!(!ix.is_empty() && ix.len() % 2 == 0);
    let mut max_val = 0_i32;
    for &v in ix {
        if v > max_val {
            max_val = v;
        }
    }
    let max = max_val as usize;

    if max == 0 {
        return 0;
    }
    if max == 1 {
        let hlen1 = HT[1].hlen;
        let mut sum = 0_i32;
        for pair in ix.chunks_exact(2) {
            let x0 = pair[0] as usize;
            let x1 = pair[1] as usize;
            sum += i32::from(hlen1[x0 + x0 + x1]);
        }
        *bits += sum;
        return 1;
    }
    if max <= 3 {
        let t1 = HUF_TBL_NO_ESC[max - 1];
        let xlen = usize::from(HT[t1].xlen);
        let table: &[u32] = if t1 == 2 { &TABLE23 } else { &TABLE56 };
        let mut sum = 0_u32;
        for pair in ix.chunks_exact(2) {
            let x0 = pair[0] as usize;
            let x1 = pair[1] as usize;
            sum += table[x0 * xlen + x1];
        }
        let sum2 = sum & 0xffff;
        let sum1 = sum >> 16;
        if sum1 > sum2 {
            *bits += sum2 as i32;
            return t1 + 1;
        }
        *bits += sum1 as i32;
        return t1;
    }
    if max <= 15 {
        let t1 = HUF_TBL_NO_ESC[max - 1];
        let xlen = usize::from(HT[t1].xlen);
        let hlen1 = HT[t1].hlen;
        let hlen2 = HT[t1 + 1].hlen;
        let hlen3 = HT[t1 + 2].hlen;
        let mut sum1 = 0_u32;
        let mut sum2 = 0_u32;
        let mut sum3 = 0_u32;
        for pair in ix.chunks_exact(2) {
            let idx = (pair[0] as usize) * xlen + (pair[1] as usize);
            sum1 += u32::from(hlen1[idx]);
            sum2 += u32::from(hlen2[idx]);
            sum3 += u32::from(hlen3[idx]);
        }
        let mut best_sum = sum1;
        let mut best_t = t1;
        if best_sum > sum2 {
            best_sum = sum2;
            best_t = t1 + 1;
        }
        if best_sum > sum3 {
            best_sum = sum3;
            best_t = t1 + 2;
        }
        *bits += best_sum as i32;
        return best_t;
    }

    if max > IXMAX_VAL {
        *bits = LARGE_BITS;
        return 0;
    }

    let rem = (max - 15) as u16;
    let mut choice2 = 24usize;
    while choice2 < 32 {
        if HT[choice2].linmax >= rem {
            break;
        }
        choice2 += 1;
    }
    let mut choice1 = choice2 - 8;
    while choice1 < 24 {
        if HT[choice1].linmax >= rem {
            break;
        }
        choice1 += 1;
    }

    let linbits = (u32::from(HT[choice1].xlen) << 16) + u32::from(HT[choice2].xlen);
    let mut sum = 0_u32;
    for pair in ix.chunks_exact(2) {
        let mut x = pair[0] as usize;
        let mut y = pair[1] as usize;
        if x >= 15 {
            x = 15;
            sum += linbits;
        }
        if y >= 15 {
            y = 15;
            sum += linbits;
        }
        sum += LARGETBL[(x << 4) + y];
    }
    let sum2 = sum & 0xffff;
    let sum1 = sum >> 16;
    if sum1 > sum2 {
        *bits += sum2 as i32;
        choice2
    } else {
        *bits += sum1 as i32;
        choice1
    }
}

/// Counts Huffman `part3` bits for an already-quantized `gi.l3_enc` (`takehiro.c:noquant_count_bits`).
pub fn noquant_count_bits(
    sfb: &ScalefacBand,
    htab: &HuffmanTables,
    use_best_huffman: u8,
    mode_gr: usize,
    gi: &mut GranuleInfo,
    mut prev_noise: Option<&mut CalcNoiseData>,
) -> i32 {
    let mut i = (((gi.max_nonzero_coeff + 2) >> 1) << 1).min(576);
    if let Some(pn) = prev_noise.as_deref_mut() {
        pn.sfb_count1 = 0;
    }

    while i > 1 {
        if (gi.l3_enc[i - 1] | gi.l3_enc[i - 2]) != 0 {
            break;
        }
        i -= 2;
    }
    gi.count1 = i;

    let mut a1 = 0_i32;
    let mut a2 = 0_i32;
    while i > 3 {
        let x4 = gi.l3_enc[i - 4];
        let x3 = gi.l3_enc[i - 3];
        let x2 = gi.l3_enc[i - 2];
        let x1 = gi.l3_enc[i - 1];
        if ((x4 | x3 | x2 | x1) as u32) > 1 {
            break;
        }
        let p = (((x4 * 2 + x3) * 2 + x2) * 2 + x1) as usize;
        a1 += i32::from(T32_L[p]);
        a2 += i32::from(T33_L[p]);
        i -= 4;
    }

    let mut bits = a1;
    gi.count1table_select = 0;
    if a1 > a2 {
        bits = a2;
        gi.count1table_select = 1;
    }

    gi.count1bits = bits;
    gi.big_values = i;
    if i == 0 {
        return bits;
    }

    let (mut reg1_end, mut reg2_end);
    if gi.block_type == SHORT_TYPE {
        reg1_end = (3 * sfb.s[3]).min(gi.big_values);
        reg2_end = gi.big_values;
    } else if gi.block_type == NORM_TYPE {
        let r0 = htab.bv_scf[i - 2];
        let r1 = htab.bv_scf[i - 1];
        gi.region0_count = r0;
        gi.region1_count = r1;
        reg2_end = sfb.l[r0 + r1 + 2];
        reg1_end = sfb.l[r0 + 1];
        if reg2_end < i {
            gi.table_select[2] = choose_table(&gi.l3_enc[reg2_end..i], &mut bits);
        }
    } else {
        gi.region0_count = 7;
        gi.region1_count = SBMAX_L - 1 - 7 - 1;
        reg1_end = sfb.l[8].min(i);
        reg2_end = i;
    }

    reg1_end = reg1_end.min(i);
    reg2_end = reg2_end.min(i);

    if reg1_end > 0 {
        gi.table_select[0] = choose_table(&gi.l3_enc[0..reg1_end], &mut bits);
    }
    if reg1_end < reg2_end {
        gi.table_select[1] = choose_table(&gi.l3_enc[reg1_end..reg2_end], &mut bits);
    }
    if use_best_huffman == 2 {
        gi.part2_3_length = bits;
        best_huffman_divide(sfb, mode_gr, gi);
        bits = gi.part2_3_length;
    }

    if let Some(pn) = prev_noise {
        if gi.block_type == NORM_TYPE {
            let mut band = 0usize;
            while sfb.l[band] < gi.big_values {
                band += 1;
            }
            pn.sfb_count1 = band;
        }
    }

    bits
}

/// Quantizes `xrpow` at `gi.global_gain` and counts Huffman `part3` bits (`takehiro.c:count_bits`).
#[allow(clippy::too_many_arguments)]
pub fn count_bits(
    sfb: &ScalefacBand,
    qt: &QuantTables,
    htab: &HuffmanTables,
    substep_shaping: u8,
    pseudohalf: &[bool; SFBMAX],
    use_best_huffman: u8,
    mode_gr: usize,
    xrpow: &[f32; 576],
    gi: &mut GranuleInfo,
    prev_noise: Option<&mut CalcNoiseData>,
) -> i32 {
    let istep = qt.ipow20[gi.global_gain as usize];
    let w = (IXMAX_VAL as f32) / istep;
    if gi.xrpow_max > w {
        return LARGE_BITS;
    }

    quantize_xrpow(xrpow, gi, istep, qt, prev_noise.as_deref());

    if (substep_shaping & 2) != 0 {
        let gain = (gi.global_gain + (gi.scalefac_scale as i32)) as usize;
        let roundfac = 0.634_521_7 / qt.ipow20[gain];
        let mut j = 0usize;
        for band in 0..gi.sfbmax {
            let width = gi.width[band];
            if !pseudohalf[band] {
                j += width;
            } else {
                for k in j..(j + width) {
                    if xrpow[k] < roundfac {
                        gi.l3_enc[k] = 0;
                    }
                }
                j += width;
            }
        }
    }

    noquant_count_bits(sfb, htab, use_best_huffman, mode_gr, gi, prev_noise)
}

fn recalc_divide_init(
    sfb: &ScalefacBand,
    gi: &GranuleInfo,
    r01_bits: &mut [i32; 23],
    r01_div: &mut [usize; 23],
    r0_tbl: &mut [usize; 23],
    r1_tbl: &mut [usize; 23],
) {
    let bigv = gi.big_values;
    r01_bits.fill(LARGE_BITS);

    for r0 in 0..16 {
        let a1 = sfb.l[r0 + 1];
        if a1 >= bigv {
            break;
        }
        let mut r0bits = 0_i32;
        let r0t = choose_table(&gi.l3_enc[0..a1], &mut r0bits);

        for r1 in 0..8 {
            let a2 = sfb.l[r0 + r1 + 2];
            if a2 >= bigv {
                break;
            }
            let mut bits = r0bits;
            let r1t = choose_table(&gi.l3_enc[a1..a2], &mut bits);
            if r01_bits[r0 + r1] > bits {
                r01_bits[r0 + r1] = bits;
                r01_div[r0 + r1] = r0;
                r0_tbl[r0 + r1] = r0t;
                r1_tbl[r0 + r1] = r1t;
            }
        }
    }
}

fn recalc_divide_sub(
    sfb: &ScalefacBand,
    cod_info2: &GranuleInfo,
    gi: &mut GranuleInfo,
    r01_bits: &[i32; 23],
    r01_div: &[usize; 23],
    r0_tbl: &[usize; 23],
    r1_tbl: &[usize; 23],
) {
    let bigv = cod_info2.big_values;
    for r2 in 2..(SBMAX_L + 1) {
        let a2 = sfb.l[r2];
        if a2 >= bigv {
            break;
        }
        let mut bits = r01_bits[r2 - 2] + cod_info2.count1bits;
        if gi.part2_3_length <= bits {
            break;
        }
        let r2t = choose_table(&cod_info2.l3_enc[a2..bigv], &mut bits);
        if gi.part2_3_length <= bits {
            continue;
        }
        *gi = cod_info2.clone();
        gi.part2_3_length = bits;
        gi.region0_count = r01_div[r2 - 2];
        gi.region1_count = r2 - 2 - r01_div[r2 - 2];
        gi.table_select[0] = r0_tbl[r2 - 2];
        gi.table_select[1] = r1_tbl[r2 - 2];
        gi.table_select[2] = r2t;
    }
}

/// Exhaustively optimizes `region0_count`/`region1_count` and `count1` boundary (`takehiro.c:best_huffman_divide`).
pub fn best_huffman_divide(sfb: &ScalefacBand, mode_gr: usize, gi: &mut GranuleInfo) {
    if gi.block_type == SHORT_TYPE && mode_gr == 1 {
        return;
    }

    let mut r01_bits = [LARGE_BITS; 23];
    let mut r01_div = [0_usize; 23];
    let mut r0_tbl = [0_usize; 23];
    let mut r1_tbl = [0_usize; 23];

    let mut cod_info2 = gi.clone();
    if gi.block_type == NORM_TYPE {
        recalc_divide_init(sfb, gi, &mut r01_bits, &mut r01_div, &mut r0_tbl, &mut r1_tbl);
        recalc_divide_sub(sfb, &cod_info2, gi, &r01_bits, &r01_div, &r0_tbl, &r1_tbl);
    }

    let bigv = cod_info2.big_values;
    if bigv == 0 || ((gi.l3_enc[bigv - 2] | gi.l3_enc[bigv - 1]) as u32) > 1 {
        return;
    }

    let mut i = gi.count1 + 2;
    if i > 576 {
        return;
    }

    cod_info2 = gi.clone();
    cod_info2.count1 = i;
    let mut a1 = 0_i32;
    let mut a2 = 0_i32;
    while i > cod_info2.big_values {
        let p = (((cod_info2.l3_enc[i - 4] * 2 + cod_info2.l3_enc[i - 3]) * 2
            + cod_info2.l3_enc[i - 2])
            * 2
            + cod_info2.l3_enc[i - 1]) as usize;
        a1 += i32::from(T32_L[p]);
        a2 += i32::from(T33_L[p]);
        i -= 4;
    }
    cod_info2.big_values = i;
    cod_info2.count1table_select = 0;
    if a1 > a2 {
        a1 = a2;
        cod_info2.count1table_select = 1;
    }
    cod_info2.count1bits = a1;

    if cod_info2.block_type == NORM_TYPE {
        recalc_divide_sub(sfb, &cod_info2, gi, &r01_bits, &r01_div, &r0_tbl, &r1_tbl);
    } else {
        cod_info2.part2_3_length = a1;
        let split = if cod_info2.block_type == SHORT_TYPE {
            (3 * sfb.s[3]).min(i)
        } else {
            sfb.l[8].min(i)
        };
        if split > 0 {
            cod_info2.table_select[0] =
                choose_table(&cod_info2.l3_enc[0..split], &mut cod_info2.part2_3_length);
        }
        if i > split {
            cod_info2.table_select[1] =
                choose_table(&cod_info2.l3_enc[split..i], &mut cod_info2.part2_3_length);
        }
        if gi.part2_3_length > cod_info2.part2_3_length {
            *gi = cod_info2;
        }
    }
}

/// Computes `part2_length` and `scalefac_compress` for `gi`, returning `true` if any scale factor overflows (`scale_bitcount`).
pub fn scale_bitcount(mode_gr: usize, gi: &mut GranuleInfo) -> bool {
    if mode_gr == 2 {
        mpeg1_scale_bitcount(gi)
    } else {
        mpeg2_scale_bitcount(gi)
    }
}

fn mpeg1_scale_bitcount(gi: &mut GranuleInfo) -> bool {
    let tab: &[i32; 16] = if gi.block_type == SHORT_TYPE {
        if gi.mixed_block_flag != 0 {
            &SCALE_MIXED
        } else {
            &SCALE_SHORT
        }
    } else {
        if gi.preflag == 0 {
            let can_pre = (11..SBPSY_L).all(|sfb| gi.scalefac[sfb] >= PRETAB[sfb]);
            if can_pre {
                gi.preflag = 1;
                for sfb in 11..SBPSY_L {
                    gi.scalefac[sfb] -= PRETAB[sfb];
                }
            }
        }
        &SCALE_LONG
    };

    let mut max_slen1 = 0_i32;
    for sfb in 0..gi.sfbdivide {
        if max_slen1 < gi.scalefac[sfb] {
            max_slen1 = gi.scalefac[sfb];
        }
    }
    let mut max_slen2 = 0_i32;
    for sfb in gi.sfbdivide..gi.sfbmax {
        if max_slen2 < gi.scalefac[sfb] {
            max_slen2 = gi.scalefac[sfb];
        }
    }

    gi.part2_length = LARGE_BITS;
    for k in 0..16 {
        if max_slen1 < SLEN1_N[k] && max_slen2 < SLEN2_N[k] && gi.part2_length > tab[k] {
            gi.part2_length = tab[k];
            gi.scalefac_compress = k;
        }
    }
    gi.part2_length == LARGE_BITS
}

fn mpeg2_scale_bitcount(gi: &mut GranuleInfo) -> bool {
    const LOG2TAB: [usize; 16] = [0, 1, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4];

    let table_number = if gi.preflag != 0 { 2 } else { 0 };
    let mut max_sfac = [0_i32; 4];
    let row_in_table;

    if gi.block_type == SHORT_TYPE {
        row_in_table = 1;
        let part_tab = &NR_OF_SFB_BLOCK[table_number][row_in_table];
        let mut sfb = 0usize;
        for partition in 0..4 {
            let nr_sfb = part_tab[partition] / 3;
            for _ in 0..nr_sfb {
                for window in 0..3 {
                    let v = gi.scalefac[sfb * 3 + window];
                    if v > max_sfac[partition] {
                        max_sfac[partition] = v;
                    }
                }
                sfb += 1;
            }
        }
    } else {
        row_in_table = 0;
        let part_tab = &NR_OF_SFB_BLOCK[table_number][row_in_table];
        let mut sfb = 0usize;
        for partition in 0..4 {
            let nr_sfb = part_tab[partition];
            for _ in 0..nr_sfb {
                let v = gi.scalefac[sfb];
                if v > max_sfac[partition] {
                    max_sfac[partition] = v;
                }
                sfb += 1;
            }
        }
    }

    for partition in 0..4 {
        if max_sfac[partition] > MAX_RANGE_SFAC_TAB[table_number][partition] {
            return true;
        }
    }

    gi.sfb_partition_table = NR_OF_SFB_BLOCK[table_number][row_in_table];
    for partition in 0..4 {
        gi.slen[partition] = LOG2TAB[max_sfac[partition].max(0) as usize];
    }

    let slen1 = gi.slen[0];
    let slen2 = gi.slen[1];
    let slen3 = gi.slen[2];
    let slen4 = gi.slen[3];

    gi.scalefac_compress = match table_number {
        0 => (((slen1 * 5) + slen2) << 4) + (slen3 << 2) + slen4,
        1 => 400 + (((slen1 * 5) + slen2) << 2) + slen3,
        _ => 500 + (slen1 * 3) + slen2,
    };

    let mut p2 = 0usize;
    for partition in 0..4 {
        p2 += gi.slen[partition] * gi.sfb_partition_table[partition];
    }
    gi.part2_length = p2 as i32;
    false
}

fn scfsi_calc(ch: usize, l3_side: &mut SideInfo) {
    let g0_sf = l3_side.tt[0][ch].scalefac;
    let gi = &mut l3_side.tt[1][ch];

    for i in 0..4 {
        let start = SCFSI_BAND[i];
        let end = SCFSI_BAND[i + 1];
        let mut can_share = true;
        for sfb in start..end {
            if g0_sf[sfb] != gi.scalefac[sfb] && gi.scalefac[sfb] >= 0 {
                can_share = false;
                break;
            }
        }
        if can_share {
            for sfb in start..end {
                gi.scalefac[sfb] = -1;
            }
            l3_side.scfsi[ch][i] = 1;
        }
    }

    let mut s1 = 0_i32;
    let mut c1 = 0_i32;
    for sfb in 0..11 {
        if gi.scalefac[sfb] == -1 {
            continue;
        }
        c1 += 1;
        if s1 < gi.scalefac[sfb] {
            s1 = gi.scalefac[sfb];
        }
    }

    let mut s2 = 0_i32;
    let mut c2 = 0_i32;
    for sfb in 11..SBPSY_L {
        if gi.scalefac[sfb] == -1 {
            continue;
        }
        c2 += 1;
        if s2 < gi.scalefac[sfb] {
            s2 = gi.scalefac[sfb];
        }
    }

    for i in 0..16 {
        if s1 < SLEN1_N[i] && s2 < SLEN2_N[i] {
            let c = (SLEN1_TAB[i] as i32) * c1 + (SLEN2_TAB[i] as i32) * c2;
            if gi.part2_length > c {
                gi.part2_length = c;
                gi.scalefac_compress = i;
            }
        }
    }
}

/// Optimizes final scale-factor representation and `scfsi` granule sharing (`takehiro.c:best_scalefac_store`).
pub fn best_scalefac_store(mode_gr: usize, gr: usize, ch: usize, l3_side: &mut SideInfo) {
    let mut recalc = false;
    {
        let gi = &mut l3_side.tt[gr][ch];
        let mut j = 0usize;
        for sfb in 0..gi.sfbmax {
            let width = gi.width[sfb];
            let all_zero = gi.l3_enc[j..(j + width)].iter().all(|&v| v == 0);
            j += width;
            if all_zero {
                gi.scalefac[sfb] = -2;
                recalc = true;
            }
        }

        if gi.scalefac_scale == 0 && gi.preflag == 0 {
            let mut s = 0_i32;
            for sfb in 0..gi.sfbmax {
                if gi.scalefac[sfb] > 0 {
                    s |= gi.scalefac[sfb];
                }
            }
            if (s & 1) == 0 && s != 0 {
                for sfb in 0..gi.sfbmax {
                    if gi.scalefac[sfb] > 0 {
                        gi.scalefac[sfb] >>= 1;
                    }
                }
                gi.scalefac_scale = 1;
                recalc = true;
            }
        }

        if gi.preflag == 0 && gi.block_type != SHORT_TYPE && mode_gr == 2 {
            let can_pre = (11..SBPSY_L)
                .all(|sfb| gi.scalefac[sfb] >= PRETAB[sfb] || gi.scalefac[sfb] == -2);
            if can_pre {
                for sfb in 11..SBPSY_L {
                    if gi.scalefac[sfb] > 0 {
                        gi.scalefac[sfb] -= PRETAB[sfb];
                    }
                }
                gi.preflag = 1;
                recalc = true;
            }
        }
    }

    if gr == 0 || l3_side.tt[0][ch].block_type == SHORT_TYPE || l3_side.tt[1][ch].block_type == SHORT_TYPE {
        // Only clear `scfsi[ch]` on gr == 0 (or short blocks) so gr == 1 doesn't wipe anything prematurely before scfsi_calc!
        l3_side.scfsi[ch] = [0; 4];
    }

    if mode_gr == 2
        && gr == 1
        && l3_side.tt[0][ch].block_type != SHORT_TYPE
        && l3_side.tt[1][ch].block_type != SHORT_TYPE
    {
        l3_side.scfsi[ch] = [0; 4];
        scfsi_calc(ch, l3_side);
        recalc = false;
    }

    let gi = &mut l3_side.tt[gr][ch];
    for sfb in 0..gi.sfbmax {
        if gi.scalefac[sfb] == -2 {
            gi.scalefac[sfb] = 0;
        }
    }
    if recalc {
        let _ = scale_bitcount(mode_gr, gi);
    }
}
