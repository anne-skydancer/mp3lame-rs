// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `vbrquantize.c` (`vbr_mtrh` / `VBR_new_iteration_loop`):
// direct per-band noise-target scale-factor search, distribution flattening under bit constraints,
// and optimal VBR frame bitrate selection.

use crate::frame::{GranuleInfo, PsyRatio, SideInfo};
use crate::huffman::{best_huffman_divide, best_scalefac_store, noquant_count_bits, scale_bitcount};
use crate::quantize::{Quantizer, ms_convert};
use crate::reservoir::Reservoir;
use crate::tables::{
    AthTables, IXMAX_VAL, MAX_BITS_PER_CHANNEL, MAX_BITS_PER_GRANULE, MPG_MD_MS_LR, PRETAB, Q_MAX,
    Q_MAX2, QuantTables, SBMAX_L, SBMAX_S, SFBMAX, SHORT_TYPE, ScalefacBand,
};

const MAX_RANGE_SHORT: [i32; SBMAX_S * 3] = [
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 7, 7, 7, 7, 7, 7, 7, 7,
    7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 0, 0, 0,
];

const MAX_RANGE_LONG: [i32; SBMAX_L] = [
    15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 15, 7, 7, 7, 7, 7, 7, 7, 7, 7, 7, 0,
];

const MAX_RANGE_LONG_LSF_PRETAB: [i32; SBMAX_L] = [
    7, 7, 7, 7, 7, 7, 3, 3, 3, 3, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

#[derive(Clone, Copy, Default)]
struct NoiseCacheEntry {
    valid: bool,
    value: f32,
}

#[derive(Clone, Copy, Default)]
struct GranuleAlgoMeta {
    mingain_l: i32,
    mingain_s: [i32; 3],
    is_short: bool,
}

/// Encodes one VBR (`vbr_mtrh`) frame and returns the selected `bitrate_index` (`VBR_new_iteration_loop`).
#[allow(clippy::too_many_arguments)]
pub fn vbr_new_iteration_loop(
    qnt: &mut Quantizer,
    sfb: &ScalefacBand,
    ath: &AthTables,
    ath_adjust_factor: f32,
    resv: &mut Reservoir,
    l3_side: &mut SideInfo,
    padding: bool,
    mode_ext: u8,
    pe: &[[f32; 2]; 2],
    ratio: &[[PsyRatio; 2]; 2],
) -> usize {
    let mut l3_xmin = [[[0.0_f32; SFBMAX]; 2]; 2];
    let mut xrpow = [[[0.0_f32; 576]; 2]; 2];
    let mut frame_bits = [0_i32; 16];
    let mut max_bits = [[0_i32; 2]; 2];

    let (_, avg_tot) = resv.frame_begin(qnt.vbr_max_bitrate_index, padding, l3_side);
    let mut pad = resv.resv_max;

    for (idx, slot) in frame_bits
        .iter_mut()
        .enumerate()
        .take(qnt.vbr_max_bitrate_index + 1)
        .skip(1)
    {
        let (fb, _) = resv.frame_begin(idx, padding, l3_side);
        *slot = fb;
    }
    let maximum_framebits = frame_bits[qnt.vbr_max_bitrate_index];

    let mut analog_silence = true;
    let mut bits = 0_i32;
    for gr in 0..qnt.mode_gr {
        let _ = qnt.on_pe(resv, pe, &mut max_bits[gr], avg_tot, gr, false);
        if mode_ext == MPG_MD_MS_LR {
            ms_convert(l3_side, gr);
        }
        for ch in 0..qnt.channels_out {
            let cod_info = &mut l3_side.tt[gr][ch];
            qnt.init_outer_loop(sfb, cod_info);
            let ath_over = qnt.calc_xmin(
                sfb,
                ath,
                ath_adjust_factor,
                &ratio[gr][ch],
                cod_info,
                &mut l3_xmin[gr][ch],
            );
            if ath_over != 0 {
                analog_silence = false;
            }
            bits += max_bits[gr][ch];
        }
    }

    if bits > maximum_framebits && bits > 0 {
        for gr in 0..qnt.mode_gr {
            for ch in 0..qnt.channels_out {
                max_bits[gr][ch] = (max_bits[gr][ch] * maximum_framebits) / bits;
            }
        }
    }
    if analog_silence {
        pad = 0;
    }

    for gr in 0..qnt.mode_gr {
        for ch in 0..qnt.channels_out {
            if !qnt.init_xrpow(&mut l3_side.tt[gr][ch], &mut xrpow[gr][ch]) {
                max_bits[gr][ch] = 0;
            }
        }
    }

    let used_bits = vbr_encode_frame(qnt, sfb, l3_side, &xrpow, &l3_xmin, &max_bits);

    let mut min_idx = if analog_silence {
        1
    } else {
        qnt.vbr_min_bitrate_index
    };
    while min_idx < qnt.vbr_max_bitrate_index && used_bits > frame_bits[min_idx] {
        min_idx += 1;
    }
    min_idx = min_idx.min(qnt.vbr_max_bitrate_index);

    let bitrate_index = if pad > 0 {
        let mut j = qnt.vbr_max_bitrate_index;
        while j > min_idx {
            let unused = frame_bits[j] - used_bits;
            if unused <= pad {
                break;
            }
            j -= 1;
        }
        j
    } else {
        min_idx
    };

    let (_full_frame_bits, mean_bits) = resv.frame_begin(bitrate_index, padding, l3_side);
    for gr in 0..qnt.mode_gr {
        for ch in 0..qnt.channels_out {
            resv.adjust(&l3_side.tt[gr][ch]);
        }
    }
    resv.frame_end(mean_bits, l3_side);

    bitrate_index
}

fn vbr_encode_frame(
    qnt: &Quantizer,
    sfb: &ScalefacBand,
    l3_side: &mut SideInfo,
    xr34orig: &[[[f32; 576]; 2]; 2],
    l3_xmin: &[[[f32; SFBMAX]; 2]; 2],
    max_bits: &[[i32; 2]; 2],
) -> i32 {
    let ngr = qnt.mode_gr;
    let nch = qnt.channels_out;
    let fast_guess = qnt.qcfg.full_outer_loop < 0;
    let allow_sfscale = qnt.qcfg.noise_shaping == 2;

    let mut sfwork = [[[0_i32; SFBMAX]; 2]; 2];
    let mut vbrsfmin = [[[0_i32; SFBMAX]; 2]; 2];
    let mut meta = [[GranuleAlgoMeta::default(); 2]; 2];

    let mut max_nbits_ch = [[0_i32; 2]; 2];
    let mut max_nbits_gr = [0_i32; 2];
    let mut max_nbits_fr = 0_i32;

    for gr in 0..ngr {
        for ch in 0..nch {
            max_nbits_ch[gr][ch] = max_bits[gr][ch];
            max_nbits_gr[gr] += max_bits[gr][ch];
            max_nbits_fr += max_bits[gr][ch];
            meta[gr][ch].is_short = l3_side.tt[gr][ch].block_type == SHORT_TYPE;
        }
    }

    for gr in 0..ngr {
        for ch in 0..nch {
            if max_bits[gr][ch] > 0 {
                let gi = &mut l3_side.tt[gr][ch];
                let vbrmax = block_sf(
                    gi,
                    &xr34orig[gr][ch],
                    &l3_xmin[gr][ch],
                    &qnt.qt,
                    fast_guess,
                    &mut meta[gr][ch],
                    &mut sfwork[gr][ch],
                    &mut vbrsfmin[gr][ch],
                );
                constrain_block(
                    gi,
                    &meta[gr][ch],
                    ngr,
                    allow_sfscale,
                    &sfwork[gr][ch],
                    &vbrsfmin[gr][ch],
                    vbrmax,
                );
                let _ = scale_bitcount(ngr, gi);
            }
        }
    }

    let mut use_nbits_ch = [[0_i32; 2]; 2];
    let mut use_nbits_gr = [0_i32; 2];
    let mut use_nbits_fr = 0_i32;

    for gr in 0..ngr {
        use_nbits_gr[gr] = 0;
        for ch in 0..nch {
            if max_bits[gr][ch] > 0 {
                let gi = &mut l3_side.tt[gr][ch];
                gi.l3_enc.fill(0);
                quantize_x34(gi, &xr34orig[gr][ch], &qnt.qt);
                gi.part2_3_length = noquant_count_bits(
                    sfb,
                    &qnt.htab,
                    qnt.qcfg.use_best_huffman,
                    ngr,
                    gi,
                    None,
                );
            }
            use_nbits_ch[gr][ch] = reduce_bit_usage(qnt, sfb, l3_side, gr, ch);
            use_nbits_gr[gr] += use_nbits_ch[gr][ch];
        }
        use_nbits_fr += use_nbits_gr[gr];
    }

    if use_nbits_fr <= max_nbits_fr {
        let mut ok = true;
        for gr in 0..ngr {
            if use_nbits_gr[gr] > MAX_BITS_PER_GRANULE {
                ok = false;
            }
            for ch in 0..nch {
                if use_nbits_ch[gr][ch] > MAX_BITS_PER_CHANNEL {
                    ok = false;
                }
            }
        }
        if ok {
            return use_nbits_fr;
        }
    }

    // Re-apportion bit budgets across granules & channels (`vbrquantize.c` lines 1185-1335)
    let mut ok = true;
    let mut sum_fr = 0_i32;
    for gr in 0..ngr {
        max_nbits_gr[gr] = 0;
        for ch in 0..nch {
            max_nbits_ch[gr][ch] = use_nbits_ch[gr][ch].min(MAX_BITS_PER_CHANNEL);
            max_nbits_gr[gr] += max_nbits_ch[gr][ch];
        }
        if max_nbits_gr[gr] > MAX_BITS_PER_GRANULE {
            let mut f = [0.0_f32; 2];
            let mut s = 0.0_f32;
            for ch in 0..nch {
                if max_nbits_ch[gr][ch] > 0 {
                    f[ch] = (max_nbits_ch[gr][ch] as f32).sqrt().sqrt();
                    s += f[ch];
                }
            }
            for ch in 0..nch {
                max_nbits_ch[gr][ch] = if s > 0.0 {
                    (((MAX_BITS_PER_GRANULE as f32) * f[ch]) / s) as i32
                } else {
                    0
                };
            }
            if nch > 1 {
                if max_nbits_ch[gr][0] > use_nbits_ch[gr][0] + 32 {
                    max_nbits_ch[gr][1] += max_nbits_ch[gr][0] - (use_nbits_ch[gr][0] + 32);
                    max_nbits_ch[gr][0] = use_nbits_ch[gr][0] + 32;
                }
                if max_nbits_ch[gr][1] > use_nbits_ch[gr][1] + 32 {
                    max_nbits_ch[gr][0] += max_nbits_ch[gr][1] - (use_nbits_ch[gr][1] + 32);
                    max_nbits_ch[gr][1] = use_nbits_ch[gr][1] + 32;
                }
                max_nbits_ch[gr][0] = max_nbits_ch[gr][0].min(MAX_BITS_PER_CHANNEL);
                max_nbits_ch[gr][1] = max_nbits_ch[gr][1].min(MAX_BITS_PER_CHANNEL);
            }
            max_nbits_gr[gr] = max_nbits_ch[gr][..nch].iter().sum();
        }
        sum_fr += max_nbits_gr[gr];
    }

    if sum_fr > max_nbits_fr {
        let mut f = [0.0_f32; 2];
        let mut s = 0.0_f32;
        for gr in 0..ngr {
            if max_nbits_gr[gr] > 0 {
                f[gr] = (max_nbits_gr[gr] as f32).sqrt();
                s += f[gr];
            }
        }
        for gr in 0..ngr {
            max_nbits_gr[gr] = if s > 0.0 {
                (((max_nbits_fr as f32) * f[gr]) / s) as i32
            } else {
                0
            };
        }
        if ngr > 1 {
            if max_nbits_gr[0] > use_nbits_gr[0] + 125 {
                max_nbits_gr[1] += max_nbits_gr[0] - (use_nbits_gr[0] + 125);
                max_nbits_gr[0] = use_nbits_gr[0] + 125;
            }
            if max_nbits_gr[1] > use_nbits_gr[1] + 125 {
                max_nbits_gr[0] += max_nbits_gr[1] - (use_nbits_gr[1] + 125);
                max_nbits_gr[1] = use_nbits_gr[1] + 125;
            }
            for slot in max_nbits_gr.iter_mut().take(ngr) {
                *slot = (*slot).min(MAX_BITS_PER_GRANULE);
            }
        }
        for gr in 0..ngr {
            let mut f_ch = [0.0_f32; 2];
            let mut s_ch = 0.0_f32;
            for ch in 0..nch {
                if max_nbits_ch[gr][ch] > 0 {
                    f_ch[ch] = (max_nbits_ch[gr][ch] as f32).sqrt();
                    s_ch += f_ch[ch];
                }
            }
            for ch in 0..nch {
                max_nbits_ch[gr][ch] = if s_ch > 0.0 {
                    (((max_nbits_gr[gr] as f32) * f_ch[ch]) / s_ch) as i32
                } else {
                    0
                };
            }
            if nch > 1 {
                if max_nbits_ch[gr][0] > use_nbits_ch[gr][0] + 32 {
                    max_nbits_ch[gr][1] += max_nbits_ch[gr][0] - (use_nbits_ch[gr][0] + 32);
                    max_nbits_ch[gr][0] = use_nbits_ch[gr][0] + 32;
                }
                if max_nbits_ch[gr][1] > use_nbits_ch[gr][1] + 32 {
                    max_nbits_ch[gr][0] += max_nbits_ch[gr][1] - (use_nbits_ch[gr][1] + 32);
                    max_nbits_ch[gr][1] = use_nbits_ch[gr][1] + 32;
                }
                for ch in 0..nch {
                    max_nbits_ch[gr][ch] = max_nbits_ch[gr][ch].min(MAX_BITS_PER_CHANNEL);
                }
            }
        }
    }

    sum_fr = 0;
    for gr in 0..ngr {
        let mut sum_gr = 0_i32;
        for ch in 0..nch {
            sum_gr += max_nbits_ch[gr][ch];
            if max_nbits_ch[gr][ch] > MAX_BITS_PER_CHANNEL {
                ok = false;
            }
        }
        sum_fr += sum_gr;
        if sum_gr > MAX_BITS_PER_GRANULE {
            ok = false;
        }
    }
    if sum_fr > max_nbits_fr {
        ok = false;
    }
    if !ok {
        max_nbits_ch = *max_bits;
    }

    for ch in 0..nch {
        l3_side.scfsi[ch] = [0; 4];
    }
    for gr in 0..ngr {
        for ch in 0..nch {
            l3_side.tt[gr][ch].scalefac_compress = 0;
        }
    }

    use_nbits_fr = 0;
    for gr in 0..ngr {
        use_nbits_gr[gr] = 0;
        for ch in 0..nch {
            if max_bits[gr][ch] > 0 {
                let cut = l3_side.tt[gr][ch].global_gain;
                for v in &mut sfwork[gr][ch] {
                    if *v > cut {
                        *v = cut;
                    }
                }
                out_of_bits_strategy(
                    qnt,
                    sfb,
                    &mut l3_side.tt[gr][ch],
                    &meta[gr][ch],
                    &xr34orig[gr][ch],
                    &sfwork[gr][ch],
                    &vbrsfmin[gr][ch],
                    max_nbits_ch[gr][ch],
                );
            }
            use_nbits_ch[gr][ch] = reduce_bit_usage(qnt, sfb, l3_side, gr, ch);
            use_nbits_gr[gr] += use_nbits_ch[gr][ch];
        }
        use_nbits_fr += use_nbits_gr[gr];
    }

    use_nbits_fr
}

fn reduce_bit_usage(
    qnt: &Quantizer,
    sfb: &ScalefacBand,
    l3_side: &mut SideInfo,
    gr: usize,
    ch: usize,
) -> i32 {
    best_scalefac_store(qnt.mode_gr, gr, ch, l3_side);
    if qnt.qcfg.use_best_huffman == 1 {
        best_huffman_divide(sfb, qnt.mode_gr, &mut l3_side.tt[gr][ch]);
    }
    l3_side.tt[gr][ch].part2_3_length + l3_side.tt[gr][ch].part2_length
}

fn find_lowest_scalefac(xr34: f32, qt: &QuantTables) -> u8 {
    let mut sf_ok = 255_u8;
    let mut sf = 128_i32;
    let mut delsf = 64_i32;
    let ixmax = IXMAX_VAL as f32;
    for _ in 0..8 {
        let xfsf = qt.ipow20[sf as usize] * xr34;
        if xfsf <= ixmax {
            sf_ok = sf as u8;
            sf -= delsf;
        } else {
            sf += delsf;
        }
        delsf >>= 1;
    }
    sf_ok
}

fn calc_sfb_noise_x34(xr: &[f32], xr34: &[f32], sf: u8, qt: &QuantTables) -> f32 {
    let sfpow = qt.pow20[(sf as usize) + Q_MAX2];
    let sfpow34 = qt.ipow20[sf as usize];
    let mut xfsf = 0.0_f32;

    for (&x_lin, &x_34) in xr.iter().zip(xr34.iter()) {
        let scaled = sfpow34 * x_34;
        let rx = (scaled as usize).min(IXMAX_VAL);
        let q = ((scaled + qt.adj43[rx]) as usize).min(IXMAX_VAL);
        let diff = x_lin.abs() - sfpow * qt.pow43[q];
        xfsf += diff * diff;
    }
    xfsf
}

fn tri_calc_sfb_noise_x34(
    xr: &[f32],
    xr34: &[f32],
    l3_xmin: f32,
    sf: u8,
    cache: &mut [NoiseCacheEntry; 256],
    qt: &QuantTables,
) -> bool {
    let idx = sf as usize;
    if !cache[idx].valid {
        cache[idx].valid = true;
        cache[idx].value = calc_sfb_noise_x34(xr, xr34, sf, qt);
    }
    if l3_xmin < cache[idx].value {
        return true;
    }
    if sf < 255 {
        let next = (sf + 1) as usize;
        if !cache[next].valid {
            cache[next].valid = true;
            cache[next].value = calc_sfb_noise_x34(xr, xr34, sf + 1, qt);
        }
        if l3_xmin < cache[next].value {
            return true;
        }
    }
    if sf > 0 {
        let prev = (sf - 1) as usize;
        if !cache[prev].valid {
            cache[prev].valid = true;
            cache[prev].value = calc_sfb_noise_x34(xr, xr34, sf - 1, qt);
        }
        if l3_xmin < cache[prev].value {
            return true;
        }
    }
    false
}

fn find_scalefac_x34(
    xr: &[f32],
    xr34: &[f32],
    l3_xmin: f32,
    sf_min: u8,
    qt: &QuantTables,
) -> u8 {
    let mut cache = [NoiseCacheEntry::default(); 256];
    let mut sf = 128_i32;
    let mut sf_ok = 255_u8;
    let mut delsf = 128_i32;
    let mut seen_good = false;

    for _ in 0..8 {
        delsf >>= 1;
        if sf <= i32::from(sf_min) {
            sf += delsf;
        } else if tri_calc_sfb_noise_x34(xr, xr34, l3_xmin, sf as u8, &mut cache, qt) {
            sf -= delsf;
        } else {
            sf_ok = sf as u8;
            sf += delsf;
            seen_good = true;
        }
    }

    let mut out = if seen_good { sf_ok } else { sf.clamp(0, 255) as u8 };
    if out < sf_min {
        out = sf_min;
    }
    out
}

fn guess_scalefac_x34(l3_xmin: f32, bw: usize, sf_min: u8) -> u8 {
    let c = 5.799_142_4_f32;
    let guess = 210 + ((c * (l3_xmin / (bw as f32)).max(1.0e-35).log10() - 0.5) as i32);
    if guess < i32::from(sf_min) {
        sf_min
    } else if guess >= 255 {
        255
    } else {
        guess as u8
    }
}

#[allow(clippy::too_many_arguments)]
fn block_sf(
    cod_info: &GranuleInfo,
    xr34_orig: &[f32; 576],
    l3_xmin: &[f32; SFBMAX],
    qt: &QuantTables,
    fast_guess: bool,
    meta: &mut GranuleAlgoMeta,
    vbrsf: &mut [i32; SFBMAX],
    vbrsfmin: &mut [i32; SFBMAX],
) -> i32 {
    let max_nonzero = cod_info.max_nonzero_coeff;
    let psymax = cod_info.psymax;
    let mut maxsf = 0_u8;
    let mut sfb = 0usize;
    let mut m_o = -1_i32;
    let mut j = 0usize;
    let mut win_i = 0usize;

    meta.mingain_l = 0;
    meta.mingain_s = [0; 3];

    while j <= max_nonzero && sfb < SFBMAX {
        let w = cod_info.width[sfb];
        let rem = max_nonzero - j + 1;
        let l = w.min(rem);

        let mut max_xr34 = 0.0_f32;
        for &v in &xr34_orig[j..(j + l)] {
            if v > max_xr34 {
                max_xr34 = v;
            }
        }

        let m1 = find_lowest_scalefac(max_xr34, qt);
        vbrsfmin[sfb] = i32::from(m1);
        if meta.mingain_l < i32::from(m1) {
            meta.mingain_l = i32::from(m1);
        }
        if meta.mingain_s[win_i] < i32::from(m1) {
            meta.mingain_s[win_i] = i32::from(m1);
        }
        win_i += 1;
        if win_i > 2 {
            win_i = 0;
        }

        let m2 = if sfb < psymax && w > 2 {
            if cod_info.energy_above_cutoff[sfb] {
                let found = if fast_guess {
                    guess_scalefac_x34(l3_xmin[sfb], l, m1)
                } else {
                    find_scalefac_x34(
                        &cod_info.xr[j..(j + l)],
                        &xr34_orig[j..(j + l)],
                        l3_xmin[sfb],
                        m1,
                        qt,
                    )
                };
                if maxsf < found {
                    maxsf = found;
                }
                if m_o < i32::from(found) && found < 255 {
                    m_o = i32::from(found);
                }
                found
            } else {
                maxsf = 255;
                255
            }
        } else {
            if maxsf < m1 {
                maxsf = m1;
            }
            maxsf
        };

        vbrsf[sfb] = i32::from(m2);
        sfb += 1;
        j += w;
    }

    while sfb < SFBMAX {
        vbrsf[sfb] = i32::from(maxsf);
        vbrsfmin[sfb] = 0;
        sfb += 1;
    }

    if m_o > -1 {
        maxsf = m_o as u8;
        for slot in vbrsf.iter_mut() {
            if *slot == 255 {
                *slot = m_o;
            }
        }
    }
    i32::from(maxsf)
}

fn quantize_x34(cod_info: &mut GranuleInfo, xr34_orig: &[f32; 576], qt: &QuantTables) {
    let ifqstep = if cod_info.scalefac_scale == 0 { 2 } else { 4 };
    let max_nonzero = cod_info.max_nonzero_coeff.min(575);
    let mut j = 0usize;
    let mut sfb = 0usize;

    while j <= max_nonzero && sfb < SFBMAX {
        let pre = if cod_info.preflag != 0 && sfb < SBMAX_L {
            PRETAB[sfb]
        } else {
            0
        };
        let s = (cod_info.scalefac[sfb] + pre) * ifqstep
            + cod_info.subblock_gain[cod_info.window[sfb]] * 8;
        let sfac = (cod_info.global_gain - s).clamp(0, (Q_MAX - 1) as i32) as usize;
        let sfpow34 = qt.ipow20[sfac];

        let w = cod_info.width[sfb];
        let count = w.min(max_nonzero - j + 1);
        for k in j..(j + count) {
            let scaled = sfpow34 * xr34_orig[k];
            let rx = (scaled as usize).min(IXMAX_VAL);
            cod_info.l3_enc[k] = ((scaled + qt.adj43[rx]) as i32).min(IXMAX_VAL as i32);
        }
        j += w;
        sfb += 1;
    }
}

fn set_subblock_gain(cod_info: &mut GranuleInfo, mingain_s: &[i32; 3], sf: &mut [i32; SFBMAX]) {
    let maxrange1 = 15_i32;
    let maxrange2 = 7_i32;
    let shift = if cod_info.scalefac_scale == 0 { 1 } else { 2 };
    let psydiv = 18.min(cod_info.psymax);
    let mut min_sbg = 7_i32;

    for i in 0..3 {
        let mut maxsf1 = 0_i32;
        let mut maxsf2 = 0_i32;
        let mut minsf = 1000_i32;

        let mut band = i;
        while band < psydiv {
            let v = -sf[band];
            if maxsf1 < v {
                maxsf1 = v;
            }
            if minsf > v {
                minsf = v;
            }
            band += 3;
        }
        while band < SFBMAX {
            let v = -sf[band];
            if maxsf2 < v {
                maxsf2 = v;
            }
            if minsf > v {
                minsf = v;
            }
            band += 3;
        }

        maxsf1 = (maxsf1 - (maxrange1 << shift)).max(maxsf2 - (maxrange2 << shift));
        cod_info.subblock_gain[i] = if minsf > 0 { minsf >> 3 } else { 0 };
        if maxsf1 > 0 {
            cod_info.subblock_gain[i] = cod_info.subblock_gain[i].max((maxsf1 + 7) >> 3);
        }
        if cod_info.subblock_gain[i] > 0
            && mingain_s[i] > (cod_info.global_gain - cod_info.subblock_gain[i] * 8)
        {
            cod_info.subblock_gain[i] = (cod_info.global_gain - mingain_s[i]) >> 3;
        }
        cod_info.subblock_gain[i] = cod_info.subblock_gain[i].clamp(0, 7);
        if min_sbg > cod_info.subblock_gain[i] {
            min_sbg = cod_info.subblock_gain[i];
        }
    }

    let sbg0 = cod_info.subblock_gain[0] * 8;
    let sbg1 = cod_info.subblock_gain[1] * 8;
    let sbg2 = cod_info.subblock_gain[2] * 8;
    let mut band = 0usize;
    while band < SFBMAX {
        sf[band] += sbg0;
        sf[band + 1] += sbg1;
        sf[band + 2] += sbg2;
        band += 3;
    }

    if min_sbg > 0 {
        for i in 0..3 {
            cod_info.subblock_gain[i] -= min_sbg;
        }
        cod_info.global_gain -= min_sbg * 8;
    }
}

fn set_scalefacs(
    cod_info: &mut GranuleInfo,
    vbrsfmin: &[i32; SFBMAX],
    sf: &mut [i32; SFBMAX],
    max_range: &[i32],
) {
    let ifqstep = if cod_info.scalefac_scale == 0 { 2 } else { 4 };
    let shift = if cod_info.scalefac_scale == 0 { 1 } else { 2 };

    if cod_info.preflag != 0 {
        for band in 11..cod_info.sfbmax.min(SBMAX_L) {
            sf[band] += PRETAB[band] * ifqstep;
        }
    }

    for band in 0..cod_info.sfbmax {
        let pre = if cod_info.preflag != 0 && band < SBMAX_L {
            PRETAB[band] * ifqstep
        } else {
            0
        };
        let gain = cod_info.global_gain - cod_info.subblock_gain[cod_info.window[band]] * 8 - pre;

        if sf[band] < 0 {
            let m = gain - vbrsfmin[band];
            let mut val = (ifqstep - 1 - sf[band]) >> shift;
            if val > max_range[band] {
                val = max_range[band];
            }
            if val > 0 && (val << shift) > m {
                val = (m >> shift).max(0);
            }
            cod_info.scalefac[band] = val.max(0);
        } else {
            cod_info.scalefac[band] = 0;
        }
    }
    for band in cod_info.sfbmax..SFBMAX {
        cod_info.scalefac[band] = 0;
    }
}

fn constrain_block(
    cod_info: &mut GranuleInfo,
    meta: &GranuleAlgoMeta,
    mode_gr: usize,
    allow_sfscale: bool,
    vbrsf: &[i32; SFBMAX],
    vbrsfmin: &[i32; SFBMAX],
    mut vbrmax: i32,
) {
    let psymax = cod_info.psymax;
    if meta.is_short {
        let mut maxover0 = 0_i32;
        let mut maxover1 = 0_i32;
        let mut delta = 0_i32;
        for band in 0..psymax {
            let v = vbrmax - vbrsf[band];
            if delta < v {
                delta = v;
            }
            let v0 = v - (4 * 14 + 2 * MAX_RANGE_SHORT[band]);
            let v1 = v - (4 * 14 + 4 * MAX_RANGE_SHORT[band]);
            if maxover0 < v0 {
                maxover0 = v0;
            }
            if maxover1 < v1 {
                maxover1 = v1;
            }
        }
        let mover = if allow_sfscale {
            maxover0.min(maxover1)
        } else {
            maxover0
        };
        if delta > mover {
            delta = mover;
        }
        vbrmax -= delta;
        maxover0 -= mover;
        maxover1 -= mover;

        if maxover0 == 0 {
            cod_info.scalefac_scale = 0;
        } else if maxover1 == 0 {
            cod_info.scalefac_scale = 1;
        }
        if vbrmax < meta.mingain_l {
            vbrmax = meta.mingain_l;
        }
        cod_info.global_gain = vbrmax.clamp(0, 255);

        let mut sf_temp = [0_i32; SFBMAX];
        for band in 0..SFBMAX {
            sf_temp[band] = vbrsf[band] - cod_info.global_gain;
        }
        set_subblock_gain(cod_info, &meta.mingain_s, &mut sf_temp);
        set_scalefacs(cod_info, vbrsfmin, &mut sf_temp, &MAX_RANGE_SHORT);
    } else {
        let mut max_rangep: &[i32] = if mode_gr == 2 {
            &MAX_RANGE_LONG
        } else {
            &MAX_RANGE_LONG_LSF_PRETAB
        };
        let mut maxover0 = 0_i32;
        let mut maxover1 = 0_i32;
        let mut maxover0p = 0_i32;
        let mut maxover1p = 0_i32;
        let mut delta = 0_i32;

        for band in 0..psymax {
            let v = vbrmax - vbrsf[band];
            if delta < v {
                delta = v;
            }
            let v0 = v - 2 * MAX_RANGE_LONG[band];
            let v1 = v - 4 * MAX_RANGE_LONG[band];
            let v0p = v - 2 * (max_rangep[band] + PRETAB[band]);
            let v1p = v - 4 * (max_rangep[band] + PRETAB[band]);
            maxover0 = maxover0.max(v0);
            maxover1 = maxover1.max(v1);
            maxover0p = maxover0p.max(v0p);
            maxover1p = maxover1p.max(v1p);
        }

        let mut vm0p = true;
        let mut vm1p = true;
        {
            let gain = (vbrmax - maxover0p).max(meta.mingain_l);
            for band in 0..psymax {
                if (gain - vbrsfmin[band]) - 2 * PRETAB[band] <= 0 {
                    vm0p = false;
                    vm1p = false;
                    break;
                }
            }
        }
        if vm1p {
            let gain = (vbrmax - maxover1p).max(meta.mingain_l);
            for band in 0..psymax {
                if (gain - vbrsfmin[band]) - 4 * PRETAB[band] <= 0 {
                    vm1p = false;
                    break;
                }
            }
        }
        if !vm0p {
            maxover0p = maxover0;
        }
        if !vm1p {
            maxover1p = maxover1;
        }
        if !allow_sfscale {
            maxover1 = maxover0;
            maxover1p = maxover0p;
        }

        let mover = maxover0.min(maxover0p).min(maxover1).min(maxover1p);
        if delta > mover {
            delta = mover;
        }
        vbrmax = (vbrmax - delta).max(meta.mingain_l);
        maxover0 -= mover;
        maxover0p -= mover;
        maxover1 -= mover;

        if maxover0 == 0 {
            cod_info.scalefac_scale = 0;
            cod_info.preflag = 0;
            max_rangep = &MAX_RANGE_LONG;
        } else if maxover0p == 0 {
            cod_info.scalefac_scale = 0;
            cod_info.preflag = 1;
        } else if maxover1 == 0 {
            cod_info.scalefac_scale = 1;
            cod_info.preflag = 0;
            max_rangep = &MAX_RANGE_LONG;
        } else {
            cod_info.scalefac_scale = 1;
            cod_info.preflag = 1;
        }

        cod_info.global_gain = vbrmax.clamp(0, 255);
        let mut sf_temp = [0_i32; SFBMAX];
        for band in 0..SFBMAX {
            sf_temp[band] = vbrsf[band] - cod_info.global_gain;
        }
        set_scalefacs(cod_info, vbrsfmin, &mut sf_temp, max_rangep);
    }
}

fn flatten_distribution(
    sfwork: &[i32; SFBMAX],
    sf_out: &mut [i32; SFBMAX],
    dm: i32,
    k: i32,
    p: i32,
) -> i32 {
    let mut sfmax = 0_i32;
    if dm > 0 {
        for i in 0..SFBMAX {
            let di = p - sfwork[i];
            let x = (sfwork[i] + (k * di) / dm).clamp(0, 255);
            sf_out[i] = x;
            if sfmax < x {
                sfmax = x;
            }
        }
    } else {
        for i in 0..SFBMAX {
            let x = sfwork[i];
            sf_out[i] = x;
            if sfmax < x {
                sfmax = x;
            }
        }
    }
    sfmax
}

#[allow(clippy::too_many_arguments)]
fn try_that_one(
    qnt: &Quantizer,
    sfb: &ScalefacBand,
    cod_info: &mut GranuleInfo,
    meta: &GranuleAlgoMeta,
    xr34_orig: &[f32; 576],
    sftemp: &[i32; SFBMAX],
    vbrsfmin: &[i32; SFBMAX],
    vbrmax: i32,
) -> i32 {
    let xrpow_max = cod_info.xrpow_max;
    constrain_block(
        cod_info,
        meta,
        qnt.mode_gr,
        qnt.qcfg.noise_shaping == 2,
        sftemp,
        vbrsfmin,
        vbrmax,
    );
    let _ = scale_bitcount(qnt.mode_gr, cod_info);
    quantize_x34(cod_info, xr34_orig, &qnt.qt);
    cod_info.part2_3_length = noquant_count_bits(
        sfb,
        &qnt.htab,
        qnt.qcfg.use_best_huffman,
        qnt.mode_gr,
        cod_info,
        None,
    );
    let nbits = cod_info.part2_3_length + cod_info.part2_length;
    cod_info.xrpow_max = xrpow_max;
    nbits
}

#[allow(clippy::too_many_arguments)]
fn out_of_bits_strategy(
    qnt: &Quantizer,
    sfb: &ScalefacBand,
    cod_info: &mut GranuleInfo,
    meta: &GranuleAlgoMeta,
    xr34_orig: &[f32; 576],
    sfwork: &[i32; SFBMAX],
    vbrsfmin: &[i32; SFBMAX],
    target: i32,
) {
    let mut wrk = [0_i32; SFBMAX];
    let dm = sfwork.iter().map(|&v| 255 - v).max().unwrap_or(0);
    let p = cod_info.global_gain;

    // Part 1: flatten distribution toward `p`
    {
        let mut bi = dm / 2;
        let mut bi_ok = -1_i32;
        let mut bu = 0_i32;
        let mut bo = dm;
        loop {
            let sfmax = flatten_distribution(sfwork, &mut wrk, dm, bi, p);
            let nbits = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &wrk, vbrsfmin, sfmax);
            if nbits <= target {
                bi_ok = bi;
                bo = bi - 1;
            } else {
                bu = bi + 1;
            }
            if bu <= bo {
                bi = (bu + bo) / 2;
            } else {
                break;
            }
        }
        if bi_ok >= 0 {
            if bi != bi_ok {
                let sfmax = flatten_distribution(sfwork, &mut wrk, dm, bi_ok, p);
                let _ = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &wrk, vbrsfmin, sfmax);
            }
            return;
        }
    }

    // Part 2: raise flattened ceiling from `p` up to `255`
    {
        let mut bi = (255 + p) / 2;
        let mut bi_ok = -1_i32;
        let mut bu = p;
        let mut bo = 255_i32;
        loop {
            let sfmax = flatten_distribution(sfwork, &mut wrk, dm, dm, bi);
            let nbits = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &wrk, vbrsfmin, sfmax);
            if nbits <= target {
                bi_ok = bi;
                bo = bi - 1;
            } else {
                bu = bi + 1;
            }
            if bu <= bo {
                bi = (bu + bo) / 2;
            } else {
                break;
            }
        }
        if bi_ok >= 0 {
            if bi != bi_ok {
                let sfmax = flatten_distribution(sfwork, &mut wrk, dm, dm, bi_ok);
                let _ = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &wrk, vbrsfmin, sfmax);
            }
            return;
        }
    }

    // Fallback: binary search global step offset
    let base_gain = cod_info.global_gain;
    let mut l = base_gain;
    let mut r = 512_i32;
    let mut curr = base_gain;
    let mut gain_ok = 1024_i32;
    while l <= r {
        curr = (l + r) >> 1;
        let delta = curr - base_gain;
        let mut sftemp = [0_i32; SFBMAX];
        let mut vbrmax = 0_i32;
        for i in 0..SFBMAX {
            let g = (wrk[i] + delta).max(vbrsfmin[i]).min(255);
            vbrmax = vbrmax.max(g);
            sftemp[i] = g;
        }
        let tot = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &sftemp, vbrsfmin, vbrmax);
        if cod_info.part2_3_length == 0 || tot < target {
            r = curr - 1;
            gain_ok = curr;
        } else {
            l = curr + 1;
            if gain_ok == 1024 {
                gain_ok = curr;
            }
        }
    }
    if gain_ok != curr {
        let delta = gain_ok - base_gain;
        let mut sftemp = [0_i32; SFBMAX];
        let mut vbrmax = 0_i32;
        for i in 0..SFBMAX {
            let g = (wrk[i] + delta).max(vbrsfmin[i]).min(255);
            vbrmax = vbrmax.max(g);
            sftemp[i] = g;
        }
        let _ = try_that_one(qnt, sfb, cod_info, meta, xr34_orig, &sftemp, vbrsfmin, vbrmax);
    }
}
