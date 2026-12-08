// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `fft.c`: Ronald Mayer / Takehiro Tominaga Fast Hartley Transform (FHT)
// with Blackman long-block (1024-pt) and Hann short-block (3 x 256-pt) psychoacoustic windows.

use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use crate::tables::{BLKSIZE, BLKSIZE_S};

const COSTAB: [f32; 8] = [
    9.238_795_3e-1,
    3.826_834_3e-1,
    9.951_847e-1,
    9.801_714e-2,
    9.996_988e-1,
    2.454_122_9e-2,
    9.999_811_6e-1,
    6.135_884_6e-3,
];

const RV_TBL: [usize; 128] = [
    0x00, 0x80, 0x40, 0xc0, 0x20, 0xa0, 0x60, 0xe0,
    0x10, 0x90, 0x50, 0xd0, 0x30, 0xb0, 0x70, 0xf0,
    0x08, 0x88, 0x48, 0xc8, 0x28, 0xa8, 0x68, 0xe8,
    0x18, 0x98, 0x58, 0xd8, 0x38, 0xb8, 0x78, 0xf8,
    0x04, 0x84, 0x44, 0xc4, 0x24, 0xa4, 0x64, 0xe4,
    0x14, 0x94, 0x54, 0xd4, 0x34, 0xb4, 0x74, 0xf4,
    0x0c, 0x8c, 0x4c, 0xcc, 0x2c, 0xac, 0x6c, 0xec,
    0x1c, 0x9c, 0x5c, 0xdc, 0x3c, 0xbc, 0x7c, 0xfc,
    0x02, 0x82, 0x42, 0xc2, 0x22, 0xa2, 0x62, 0xe2,
    0x12, 0x92, 0x52, 0xd2, 0x32, 0xb2, 0x72, 0xf2,
    0x0a, 0x8a, 0x4a, 0xca, 0x2a, 0xaa, 0x6a, 0xea,
    0x1a, 0x9a, 0x5a, 0xda, 0x3a, 0xba, 0x7a, 0xfa,
    0x06, 0x86, 0x46, 0xc6, 0x26, 0xa6, 0x66, 0xe6,
    0x16, 0x96, 0x56, 0xd6, 0x36, 0xb6, 0x76, 0xf6,
    0x0e, 0x8e, 0x4e, 0xce, 0x2e, 0xae, 0x6e, 0xee,
    0x1e, 0x9e, 0x5e, 0xde, 0x3e, 0xbe, 0x7e, 0xfe,
];

/// Precomputed Blackman (1024) and half-Hann (128) analysis windows for LAME's FHT.
#[derive(Debug, Clone)]
pub struct FftTables {
    /// 1024-point Blackman window (`fft.c:init_fft`).
    pub window: [f32; BLKSIZE],
    /// Half-symmetric 256-point Hann window (`0..128`, `fft.c:init_fft`).
    pub window_s: [f32; BLKSIZE_S / 2],
}

impl FftTables {
    /// Initializes LAME's Blackman and Hann psychoacoustic FFT windows.
    pub fn new() -> Self {
        let mut window = [0.0_f32; BLKSIZE];
        for (i, slot) in window.iter_mut().enumerate() {
            let phase = 2.0 * PI * (i as f64 + 0.5) / (BLKSIZE as f64);
            *slot = (0.42 - 0.5 * phase.cos() + 0.08 * (2.0 * phase).cos()) as f32;
        }
        let mut window_s = [0.0_f32; BLKSIZE_S / 2];
        for (i, slot) in window_s.iter_mut().enumerate() {
            let phase = 2.0 * PI * (i as f64 + 0.5) / (BLKSIZE_S as f64);
            *slot = (0.5 * (1.0 - phase.cos())) as f32;
        }
        Self { window, window_s }
    }

    /// In-place radix-4 Fast Hartley Transform over `fz[0..n]` (`n` must be `256` or `1024`).
    pub fn fht(fz: &mut [f32], n: usize) {
        let sqrt2 = SQRT_2 as f32;
        let mut tri_idx = 0usize;
        let mut k4 = 4usize;
        while k4 < n {
            let kx = k4 >> 1;
            let k1 = k4;
            let k2 = k4 << 1;
            let k3 = k2 + k1;
            k4 = k2 << 1;

            let mut fi = 0usize;
            while fi < n {
                let gi = fi + kx;
                let f1 = fz[fi] - fz[fi + k1];
                let f0 = fz[fi] + fz[fi + k1];
                let f3 = fz[fi + k2] - fz[fi + k3];
                let f2 = fz[fi + k2] + fz[fi + k3];
                fz[fi + k2] = f0 - f2;
                fz[fi] = f0 + f2;
                fz[fi + k3] = f1 - f3;
                fz[fi + k1] = f1 + f3;

                let g1 = fz[gi] - fz[gi + k1];
                let g0 = fz[gi] + fz[gi + k1];
                let g3 = sqrt2 * fz[gi + k3];
                let g2 = sqrt2 * fz[gi + k2];
                fz[gi + k2] = g0 - g2;
                fz[gi] = g0 + g2;
                fz[gi + k3] = g1 - g3;
                fz[gi + k1] = g1 + g3;

                fi += k4;
            }

            let mut c1 = COSTAB[tri_idx];
            let mut s1 = COSTAB[tri_idx + 1];
            for i in 1..kx {
                let c2 = 1.0 - (2.0 * s1) * s1;
                let s2 = (2.0 * s1) * c1;
                let mut fi_base = i;
                let mut gi_base = k1 - i;
                while fi_base < n {
                    let b_1 = s2 * fz[fi_base + k1] - c2 * fz[gi_base + k1];
                    let a_1 = c2 * fz[fi_base + k1] + s2 * fz[gi_base + k1];
                    let f1 = fz[fi_base] - a_1;
                    let f0 = fz[fi_base] + a_1;
                    let g1 = fz[gi_base] - b_1;
                    let g0 = fz[gi_base] + b_1;

                    let b_3 = s2 * fz[fi_base + k3] - c2 * fz[gi_base + k3];
                    let a_3 = c2 * fz[fi_base + k3] + s2 * fz[gi_base + k3];
                    let f3 = fz[fi_base + k2] - a_3;
                    let f2 = fz[fi_base + k2] + a_3;
                    let g3 = fz[gi_base + k2] - b_3;
                    let g2 = fz[gi_base + k2] + b_3;

                    let b_a = s1 * f2 - c1 * g3;
                    let a_a = c1 * f2 + s1 * g3;
                    fz[fi_base + k2] = f0 - a_a;
                    fz[fi_base] = f0 + a_a;
                    fz[gi_base + k3] = g1 - b_a;
                    fz[gi_base + k1] = g1 + b_a;

                    let b_b = c1 * g2 - s1 * f3;
                    let a_b = s1 * g2 + c1 * f3;
                    fz[gi_base + k2] = g0 - a_b;
                    fz[gi_base] = g0 + a_b;
                    fz[fi_base + k3] = f1 - b_b;
                    fz[fi_base + k1] = f1 + b_b;

                    fi_base += k4;
                    gi_base += k4;
                }
                let old_c1 = c1;
                c1 = old_c1 * COSTAB[tri_idx] - s1 * COSTAB[tri_idx + 1];
                s1 = old_c1 * COSTAB[tri_idx + 1] + s1 * COSTAB[tri_idx];
            }
            tri_idx += 2;
        }
    }

    /// Computes a 1024-point Blackman-windowed FHT for channel `chn` (`0=L`, `1=R`, `2=Mid`, `3=Side`).
    pub fn fft_long(&self, x: &mut [f32; BLKSIZE], chn: usize, buf_l: &[f32], buf_r: &[f32]) {
        let sample_at = |idx: usize| -> f32 {
            match chn {
                0 => buf_l[idx],
                1 => buf_r[idx],
                2 => (buf_l[idx] + buf_r[idx]) * (FRAC_1_SQRT_2 as f32),
                _ => (buf_l[idx] - buf_r[idx]) * (FRAC_1_SQRT_2 as f32),
            }
        };

        let mut pos = BLKSIZE / 2;
        for jj in (0..(BLKSIZE / 8)).rev() {
            let i = RV_TBL[jj];

            let f0_raw = self.window[i] * sample_at(i);
            let w0 = self.window[i + 0x200] * sample_at(i + 0x200);
            let f1 = f0_raw - w0;
            let f0 = f0_raw + w0;
            let f2_raw = self.window[i + 0x100] * sample_at(i + 0x100);
            let w1 = self.window[i + 0x300] * sample_at(i + 0x300);
            let f3 = f2_raw - w1;
            let f2 = f2_raw + w1;

            pos -= 4;
            x[pos] = f0 + f2;
            x[pos + 2] = f0 - f2;
            x[pos + 1] = f1 + f3;
            x[pos + 3] = f1 - f3;

            let g0_raw = self.window[i + 0x001] * sample_at(i + 0x001);
            let gw0 = self.window[i + 0x201] * sample_at(i + 0x201);
            let g1 = g0_raw - gw0;
            let g0 = g0_raw + gw0;
            let g2_raw = self.window[i + 0x101] * sample_at(i + 0x101);
            let gw1 = self.window[i + 0x301] * sample_at(i + 0x301);
            let g3 = g2_raw - gw1;
            let g2 = g2_raw + gw1;

            let hi = pos + BLKSIZE / 2;
            x[hi] = g0 + g2;
            x[hi + 2] = g0 - g2;
            x[hi + 1] = g1 + g3;
            x[hi + 3] = g1 - g3;
        }

        Self::fht(x, BLKSIZE);
    }

    /// Computes three 256-point Hann-windowed short-block FHTs (`b = 0..3`) for channel `chn`.
    pub fn fft_short(
        &self,
        x_real: &mut [[f32; BLKSIZE_S]; 3],
        chn: usize,
        buf_l: &[f32],
        buf_r: &[f32],
    ) {
        let sample_at = |idx: usize| -> f32 {
            match chn {
                0 => buf_l[idx],
                1 => buf_r[idx],
                2 => (buf_l[idx] + buf_r[idx]) * (FRAC_1_SQRT_2 as f32),
                _ => (buf_l[idx] - buf_r[idx]) * (FRAC_1_SQRT_2 as f32),
            }
        };

        for (b, x_sub) in x_real.iter_mut().enumerate() {
            let k = (576 / 3) * (b + 1);
            let mut pos = BLKSIZE_S / 2;
            for j in (0..(BLKSIZE_S / 8)).rev() {
                let i = RV_TBL[j << 2];

                let f0_raw = self.window_s[i] * sample_at(i + k);
                let w0 = self.window_s[0x7f - i] * sample_at(i + k + 0x80);
                let f1 = f0_raw - w0;
                let f0 = f0_raw + w0;
                let f2_raw = self.window_s[i + 0x40] * sample_at(i + k + 0x40);
                let w1 = self.window_s[0x3f - i] * sample_at(i + k + 0xc0);
                let f3 = f2_raw - w1;
                let f2 = f2_raw + w1;

                pos -= 4;
                x_sub[pos] = f0 + f2;
                x_sub[pos + 2] = f0 - f2;
                x_sub[pos + 1] = f1 + f3;
                x_sub[pos + 3] = f1 - f3;

                let g0_raw = self.window_s[i + 1] * sample_at(i + k + 1);
                let gw0 = self.window_s[0x7e - i] * sample_at(i + k + 0x81);
                let g1 = g0_raw - gw0;
                let g0 = g0_raw + gw0;
                let g2_raw = self.window_s[i + 0x41] * sample_at(i + k + 0x41);
                let gw1 = self.window_s[0x3e - i] * sample_at(i + k + 0xc1);
                let g3 = g2_raw - gw1;
                let g2 = g2_raw + gw1;

                let hi = pos + BLKSIZE_S / 2;
                x_sub[hi] = g0 + g2;
                x_sub[hi + 2] = g0 - g2;
                x_sub[hi + 1] = g1 + g3;
                x_sub[hi + 3] = g1 - g3;
            }

            Self::fht(x_sub, BLKSIZE_S);
        }
    }
}

impl Default for FftTables {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fht_long_isolates_pure_sine_bin_cleanly() {
        let fft = FftTables::new();
        let bin = 32usize; // Exact integer cycle bin inside 1024-pt window
        let mut pcm = [0.0_f32; BLKSIZE];
        for (n, s) in pcm.iter_mut().enumerate() {
            *s = 16384.0 * ((2.0 * PI * (bin as f64) * (n as f64)) / (BLKSIZE as f64)).sin() as f32;
        }
        let mut fht_out = [0.0_f32; BLKSIZE];
        fft.fft_long(&mut fht_out, 0, &pcm, &pcm);

        // In LAME's FHT output layout, power at bin `j` (`1..512`) is `0.5 * (x[j]^2 + x[1024 - j]^2)`.
        let mut peak_bin = 0usize;
        let mut peak_ener = 0.0_f32;
        for j in 1..(BLKSIZE / 2) {
            let e = 0.5 * (fht_out[j] * fht_out[j] + fht_out[BLKSIZE - j] * fht_out[BLKSIZE - j]);
            if e > peak_ener {
                peak_ener = e;
                peak_bin = j;
            }
        }
        assert_eq!(peak_bin, bin);
        // Side-lobe 10 bins away must be >60 dB below the Blackman main lobe
        let far = bin + 10;
        let far_ener =
            0.5 * (fht_out[far] * fht_out[far] + fht_out[BLKSIZE - far] * fht_out[BLKSIZE - far]);
        assert!(peak_ener > far_ener * 1_000_000.0);
    }
}
