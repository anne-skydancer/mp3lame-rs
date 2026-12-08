// mp3lame-rs — Safe, pure-Rust port of libmp3lame 3.100
// Copyright (C) 2026 Anne Skydancer and Contributors
//
// SPDX-License-Identifier: GPL-3.0-or-later
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

#![forbid(unsafe_code)]
#![warn(missing_docs)]

//! `mp3lame-rs` is a 100% safe, zero-C-dependency Rust port of the LAME 3.100
//! (`libmp3lame`) MPEG-1 / MPEG-2 / MPEG-2.5 Layer III audio encoder.
//!
//! Designed for real-time streaming and classical/orchestral psychoacoustic fidelity
//! (including seamless integration into the Shostakovich broadcast engine).

use std::fmt;

use crate::bitstream::BitstreamWriter;
use crate::frame::{PsyRatio, SideInfo};
use crate::mdct::MdctState;
use crate::psymodel::{GranulePsyResult, PsyModel, PsyTuning};
use crate::quantize::{QuantQualityConfig, Quantizer};
use crate::reservoir::{Reservoir, ReservoirConstraint};
use crate::tables::{
    AthTables, BLKSIZE, ENCDELAY, FFTOFFSET, MDCTDELAY, MPG_MD_MS_LR, POSTDELAY, SHORT_TYPE,
    ScalefacBand, bitrate_index,
};
use crate::vbr::vbr_new_iteration_loop;
use crate::xing::XingState;

/// Layer III bitstream formatter, header ring buffer, and ancillary data writer.
pub mod bitstream;
/// Fast Hartley Transform (1024-point Blackman long-block and 3x256-point Hann short-block analysis).
pub mod fft;
/// Layer III frame header geometry, granule state, and side information structures.
pub mod frame;
/// Takehiro Tominaga non-linear `x^(3/4)` quantization, Huffman codebook selection, and `scfsi` sharing.
pub mod huffman;
/// 32-subband polyphase synthesis filterbank, 18-point/6-point MDCT, and aliasing-reduction butterflies.
pub mod mdct;
/// `nspsytune` / `vbrpsy` psychoacoustic masking, transient block-switching, and Mid/Side stereo model.
pub mod psymodel;
/// Two-loop rate-distortion noise-shaping quantizer and CBR/ABR frame iteration loops.
pub mod quantize;
/// Layer III bit reservoir accounting and ancillary bit draining.
pub mod reservoir;
/// ISO/IEC 11172-3, 13818-3, and LAME 3.100 Layer III constants, scale-factor bands, and Huffman codebooks.
pub mod tables;
/// `vbr_mtrh` (`VBR-new`) direct per-band noise-target variable-bitrate quantizer.
pub mod vbr;
/// Xing / Info VBR seek table, `LAME3.100` gapless delay/padding tag, and CRC-16 verifier.
pub mod xing;

/// MPEG audio version selected from the target sample rate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MpegVersion {
    /// MPEG-1 (`32_000`, `44_100`, `48_000` Hz; 1152 samples/frame, 2 granules).
    Mpeg1,
    /// MPEG-2 (`16_000`, `22_050`, `24_000` Hz; 576 samples/frame, 1 granule).
    Mpeg2,
    /// MPEG-2.5 (`8_000`, `11_025`, `12_000` Hz; 576 samples/frame, 1 granule).
    Mpeg2_5,
}

impl MpegVersion {
    /// Selects the MPEG version corresponding to an exact Layer III output sample rate.
    pub const fn from_sample_rate(sample_rate_hz: u32) -> Option<Self> {
        match sample_rate_hz {
            32_000 | 44_100 | 48_000 => Some(Self::Mpeg1),
            16_000 | 22_050 | 24_000 => Some(Self::Mpeg2),
            8_000 | 11_025 | 12_000 => Some(Self::Mpeg2_5),
            _ => None,
        }
    }

    /// Number of PCM samples per channel in one encoded MP3 frame.
    pub const fn samples_per_frame(self) -> usize {
        match self {
            Self::Mpeg1 => 1152,
            Self::Mpeg2 | Self::Mpeg2_5 => 576,
        }
    }

    /// Number of granules per MP3 frame.
    pub const fn granules_per_frame(self) -> usize {
        match self {
            Self::Mpeg1 => 2,
            Self::Mpeg2 | Self::Mpeg2_5 => 1,
        }
    }
}

/// Stereo / channel coding mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChannelMode {
    /// Independent Left/Right stereo channels.
    Stereo,
    /// LAME Mid/Side adaptive joint stereo (default for stereo streams).
    JointStereo,
    /// Single mono channel.
    Mono,
}

/// Rate control mode matching LAME's CBR, ABR, and VBR (`mtrh` / VBR-new) modes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RateMode {
    /// Constant bitrate in kbps (e.g. `128`, `192`, `256`, `320`).
    Cbr {
        /// Target constant bitrate in kilobits per second.
        kbps: u16,
    },
    /// Average bitrate target in kbps.
    Abr {
        /// Target average bitrate in kilobits per second.
        target_kbps: u16,
    },
    /// LAME `vbr_mtrh` variable bitrate quality (`0` = highest quality, `9` = smallest).
    Vbr {
        /// VBR quality index in `0..=9`.
        quality: u8,
    },
}

/// Configuration parameters for [`LameEncoder`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EncoderConfig {
    /// Input/output sample rate in Hz (e.g. `44_100` or `48_000`).
    pub sample_rate_hz: u32,
    /// Channel coding mode.
    pub channel_mode: ChannelMode,
    /// Bitrate / VBR rate-control mode.
    pub rate_mode: RateMode,
    /// Internal algorithm quality (`0..=9`, where `2` is LAME's high-quality default).
    pub quality: u8,
    /// Emit LAME/Xing gapless delay & padding header frame when encoding finite files.
    pub write_xing_lame_tag: bool,
}

impl Default for EncoderConfig {
    fn default() -> Self {
        Self {
            sample_rate_hz: 48_000,
            channel_mode: ChannelMode::JointStereo,
            rate_mode: RateMode::Cbr { kbps: 192 },
            quality: 2,
            write_xing_lame_tag: false,
        }
    }
}

/// Errors returned during encoder initialization or frame encoding.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum EncodeError {
    /// Unsupported MPEG Layer III sample rate.
    UnsupportedSampleRate(u32),
    /// Invalid quality parameter (`must be in 0..=9`).
    InvalidQuality(u8),
    /// Invalid CBR bitrate for the selected MPEG version.
    InvalidBitrate {
        /// Selected MPEG version.
        version: MpegVersion,
        /// Requested bitrate in kbps.
        kbps: u16,
    },
    /// Planar left/right input slices had different sample lengths.
    ChannelLengthMismatch {
        /// Left channel slice length.
        left: usize,
        /// Right channel slice length.
        right: usize,
    },
    /// Interleaved stereo buffer had an odd number of samples.
    UnalignedInterleavedInput(usize),
}

impl fmt::Display for EncodeError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnsupportedSampleRate(hz) => {
                write!(f, "unsupported MPEG Layer III sample rate: {hz} Hz")
            }
            Self::InvalidQuality(q) => {
                write!(f, "quality {q} out of range (expected 0..=9)")
            }
            Self::InvalidBitrate { version, kbps } => {
                write!(f, "invalid CBR bitrate {kbps} kbps for {version:?}")
            }
            Self::ChannelLengthMismatch { left, right } => {
                write!(f, "planar channel length mismatch: left={left}, right={right}")
            }
            Self::UnalignedInterleavedInput(len) => {
                write!(
                    f,
                    "interleaved stereo buffer length {len} is not a multiple of 2"
                )
            }
        }
    }
}

impl std::error::Error for EncodeError {}

const MPEG1_BITRATES: [u16; 14] = [
    32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 224, 256, 320,
];
const MPEG2_BITRATES: [u16; 14] = [8, 16, 24, 32, 40, 48, 56, 64, 80, 96, 112, 128, 144, 160];
const MPEG2_5_BITRATES: [u16; 8] = [8, 16, 24, 32, 40, 48, 56, 64];

/// Internal sliding-window capacity per channel (`3 * 1152 + ENCDELAY - MDCTDELAY`, `lame.c:MFSIZE`).
const MFSIZE: usize = 3 * 1152 + ENCDELAY - MDCTDELAY;

/// Safe pure-Rust LAME Layer III encoder instance.
#[derive(Debug)]
pub struct LameEncoder {
    config: EncoderConfig,
    version: MpegVersion,
    channels_out: usize,
    mode_gr: usize,
    sfb: ScalefacBand,
    ath_tables: AthTables,
    psy: PsyModel,
    mdct: MdctState,
    quantizer: Quantizer,
    reservoir: Reservoir,
    bitstream: BitstreamWriter,
    side_info: SideInfo,
    xing: XingState,
    pending_xing_placeholder: Option<Vec<u8>>,

    mfbuf: Box<[[f32; MFSIZE]; 2]>,
    mf_size: usize,
    mf_needed: usize,
    mf_samples_to_encode: isize,
    frame_primed: bool,
    frame_number: u64,

    cbr_bitrate_index: usize,
    last_bitrate_index: usize,
    last_padding: bool,
    frac_spf: i64,
    slot_lag: i64,
    encoder_padding: usize,
}

impl LameEncoder {
    /// Validates `config` and constructs a ready-to-stream pure-Rust LAME encoder.
    pub fn new(config: EncoderConfig) -> Result<Self, EncodeError> {
        let version = MpegVersion::from_sample_rate(config.sample_rate_hz)
            .ok_or(EncodeError::UnsupportedSampleRate(config.sample_rate_hz))?;

        if config.quality > 9 {
            return Err(EncodeError::InvalidQuality(config.quality));
        }

        let mut cbr_bitrate_index = 1usize;
        match config.rate_mode {
            RateMode::Cbr { kbps } => {
                let valid = match version {
                    MpegVersion::Mpeg1 => MPEG1_BITRATES.contains(&kbps),
                    MpegVersion::Mpeg2 => MPEG2_BITRATES.contains(&kbps),
                    MpegVersion::Mpeg2_5 => MPEG2_5_BITRATES.contains(&kbps),
                };
                if !valid {
                    return Err(EncodeError::InvalidBitrate { version, kbps });
                }
                cbr_bitrate_index =
                    bitrate_index(version, kbps).expect("validated CBR bitrate index");
            }
            RateMode::Abr { target_kbps } => {
                let max_abr = if version == MpegVersion::Mpeg2_5 {
                    64
                } else if version == MpegVersion::Mpeg2 {
                    160
                } else {
                    320
                };
                if !(8..=max_abr).contains(&target_kbps) {
                    return Err(EncodeError::InvalidBitrate {
                        version,
                        kbps: target_kbps,
                    });
                }
            }
            RateMode::Vbr { quality } => {
                if quality > 9 {
                    return Err(EncodeError::InvalidQuality(quality));
                }
            }
        }

        let channels_out = if config.channel_mode == ChannelMode::Mono {
            1
        } else {
            2
        };
        let mode_gr = version.granules_per_frame();
        let spf = version.samples_per_frame();

        let sfb =
            ScalefacBand::for_sample_rate(config.sample_rate_hz).expect("validated sample rate");
        let tuning = PsyTuning::from_config(config.rate_mode, config.channel_mode);
        let ath_tables =
            AthTables::compute(config.sample_rate_hz, &sfb, tuning.ath_curve, tuning.ath_offset_db);
        let psy = PsyModel::new(
            config.sample_rate_hz,
            config.channel_mode,
            mode_gr,
            &sfb,
            tuning,
        );
        let is_vbr = matches!(config.rate_mode, RateMode::Vbr { .. });
        let qcfg = QuantQualityConfig::from_quality(config.quality, &tuning, is_vbr);
        let quantizer = Quantizer::new(
            version,
            config.sample_rate_hz,
            channels_out,
            &sfb,
            qcfg,
            psy.decay,
        );

        let bitstream =
            BitstreamWriter::new(version, config.sample_rate_hz, config.channel_mode, false);
        let sideinfo_len = bitstream.sideinfo_len();
        let reservoir = Reservoir::new(
            version,
            config.sample_rate_hz,
            sideinfo_len,
            false,
            ReservoirConstraint::Default,
        );
        let (xing, pending_xing_placeholder) = XingState::new(&config, version, sideinfo_len);

        let mf_needed = (BLKSIZE + spf - FFTOFFSET).max(512 + spf - 32);

        let (frac_spf, slot_lag) = match config.rate_mode {
            RateMode::Cbr { kbps } => {
                let mult = if version == MpegVersion::Mpeg1 {
                    2_i64
                } else {
                    1_i64
                };
                let frac = (mult * 72_000 * i64::from(kbps)) % i64::from(config.sample_rate_hz);
                (frac, frac)
            }
            RateMode::Abr { .. } | RateMode::Vbr { .. } => (0, 0),
        };

        Ok(Self {
            config,
            version,
            channels_out,
            mode_gr,
            sfb,
            ath_tables,
            psy,
            mdct: MdctState::new(),
            quantizer,
            reservoir,
            bitstream,
            side_info: SideInfo::default(),
            xing,
            pending_xing_placeholder,
            mfbuf: Box::new([[0.0_f32; MFSIZE]; 2]),
            mf_size: ENCDELAY - MDCTDELAY,
            mf_needed,
            mf_samples_to_encode: (ENCDELAY + POSTDELAY) as isize,
            frame_primed: false,
            frame_number: 0,
            cbr_bitrate_index,
            last_bitrate_index: cbr_bitrate_index,
            last_padding: false,
            frac_spf,
            slot_lag,
            encoder_padding: 0,
        })
    }

    /// Returns the active encoder configuration.
    pub fn config(&self) -> &EncoderConfig {
        &self.config
    }

    /// Returns the MPEG version derived from the sample rate.
    pub const fn mpeg_version(&self) -> MpegVersion {
        self.version
    }

    /// Returns the number of encoded audio MP3 frames emitted so far.
    pub const fn frames_encoded(&self) -> u64 {
        self.frame_number
    }

    /// Fixed LAME gapless encoder delay (`576` samples per channel).
    pub const fn encoder_delay(&self) -> usize {
        ENCDELAY
    }

    /// Trailing gapless padding samples added during [`LameEncoder::flush`].
    pub const fn encoder_padding(&self) -> usize {
        self.encoder_padding
    }

    /// Encodes interleaved normalized `f32` PCM (`[-1.0, 1.0]`) and appends completed MP3 bytes to `out`.
    ///
    /// - For [`ChannelMode::Stereo`] and [`ChannelMode::JointStereo`], `pcm_interleaved` must contain
    ///   `[L0, R0, L1, R1, ...]` (`len % 2 == 0`).
    /// - For [`ChannelMode::Mono`], `pcm_interleaved` contains mono `[M0, M1, ...]`.
    ///
    /// Returns the number of bytes appended to `out`.
    pub fn encode_interleaved_f32(
        &mut self,
        pcm_interleaved: &[f32],
        out: &mut Vec<u8>,
    ) -> Result<usize, EncodeError> {
        if pcm_interleaved.is_empty() {
            return Ok(0);
        }
        let start_len = out.len();
        self.emit_pending_xing_placeholder(out);

        if self.channels_out == 1 {
            let mut offset = 0usize;
            while offset < pcm_interleaved.len() {
                let space = MFSIZE - self.mf_size;
                let chunk = (pcm_interleaved.len() - offset).min(space);
                for i in 0..chunk {
                    let s = pcm_interleaved[offset + i] * 32_767.0;
                    self.mfbuf[0][self.mf_size + i] = s;
                }
                offset += chunk;
                self.advance_and_encode(chunk, out);
            }
        } else {
            if pcm_interleaved.len() % 2 != 0 {
                return Err(EncodeError::UnalignedInterleavedInput(
                    pcm_interleaved.len(),
                ));
            }
            let total_frames = pcm_interleaved.len() / 2;
            let mut offset = 0usize;
            while offset < total_frames {
                let space = MFSIZE - self.mf_size;
                let chunk = (total_frames - offset).min(space);
                for i in 0..chunk {
                    let base = (offset + i) * 2;
                    self.mfbuf[0][self.mf_size + i] = pcm_interleaved[base] * 32_767.0;
                    self.mfbuf[1][self.mf_size + i] = pcm_interleaved[base + 1] * 32_767.0;
                }
                offset += chunk;
                self.advance_and_encode(chunk, out);
            }
        }

        Ok(out.len() - start_len)
    }

    /// Encodes planar normalized `f32` PCM (`[-1.0, 1.0]`) and appends completed MP3 bytes to `out`.
    ///
    /// For [`ChannelMode::Mono`], `right` may be empty or equal in length to `left` (if equal and
    /// non-empty when downmixing is desired, pass mono in `left` and `&[]` in `right`).
    pub fn encode_planar_f32(
        &mut self,
        left: &[f32],
        right: &[f32],
        out: &mut Vec<u8>,
    ) -> Result<usize, EncodeError> {
        if self.channels_out == 2 && left.len() != right.len() {
            return Err(EncodeError::ChannelLengthMismatch {
                left: left.len(),
                right: right.len(),
            });
        }
        if left.is_empty() {
            return Ok(0);
        }
        let start_len = out.len();
        self.emit_pending_xing_placeholder(out);

        let mut offset = 0usize;
        while offset < left.len() {
            let space = MFSIZE - self.mf_size;
            let chunk = (left.len() - offset).min(space);
            for i in 0..chunk {
                self.mfbuf[0][self.mf_size + i] = left[offset + i] * 32_767.0;
            }
            if self.channels_out == 2 {
                for i in 0..chunk {
                    self.mfbuf[1][self.mf_size + i] = right[offset + i] * 32_767.0;
                }
            }
            offset += chunk;
            self.advance_and_encode(chunk, out);
        }

        Ok(out.len() - start_len)
    }

    /// Encodes interleaved signed 16-bit PCM (`i16`) and appends completed MP3 bytes to `out`.
    pub fn encode_interleaved_i16(
        &mut self,
        pcm_interleaved: &[i16],
        out: &mut Vec<u8>,
    ) -> Result<usize, EncodeError> {
        if pcm_interleaved.is_empty() {
            return Ok(0);
        }
        let start_len = out.len();
        self.emit_pending_xing_placeholder(out);

        if self.channels_out == 1 {
            let mut offset = 0usize;
            while offset < pcm_interleaved.len() {
                let space = MFSIZE - self.mf_size;
                let chunk = (pcm_interleaved.len() - offset).min(space);
                for i in 0..chunk {
                    self.mfbuf[0][self.mf_size + i] = f32::from(pcm_interleaved[offset + i]);
                }
                offset += chunk;
                self.advance_and_encode(chunk, out);
            }
        } else {
            if pcm_interleaved.len() % 2 != 0 {
                return Err(EncodeError::UnalignedInterleavedInput(
                    pcm_interleaved.len(),
                ));
            }
            let total_frames = pcm_interleaved.len() / 2;
            let mut offset = 0usize;
            while offset < total_frames {
                let space = MFSIZE - self.mf_size;
                let chunk = (total_frames - offset).min(space);
                for i in 0..chunk {
                    let base = (offset + i) * 2;
                    self.mfbuf[0][self.mf_size + i] = f32::from(pcm_interleaved[base]);
                    self.mfbuf[1][self.mf_size + i] = f32::from(pcm_interleaved[base + 1]);
                }
                offset += chunk;
                self.advance_and_encode(chunk, out);
            }
        }

        Ok(out.len() - start_len)
    }

    /// Flushes internal lookahead & MDCT overlap buffers with exact LAME gapless padding and drains
    /// the final frame (`lame.c:lame_encode_flush`).
    pub fn flush(&mut self, out: &mut Vec<u8>) -> Result<usize, EncodeError> {
        if self.mf_samples_to_encode < 1 {
            return Ok(0);
        }
        let start_len = out.len();
        self.emit_pending_xing_placeholder(out);

        let spf = self.version.samples_per_frame() as isize;
        let samples_to_encode = self.mf_samples_to_encode - (POSTDELAY as isize);
        let mut end_padding = spf - samples_to_encode.rem_euclid(spf);
        if end_padding < 576 {
            end_padding += spf;
        }
        self.encoder_padding = end_padding as usize;

        let mut frames_left = (samples_to_encode + end_padding) / spf;
        while frames_left > 0 {
            let prev_frame = self.frame_number;
            let bunch = (self.mf_needed - self.mf_size).clamp(1, 1152);
            let space = MFSIZE - self.mf_size;
            let chunk = bunch.min(space);
            for ch in 0..self.channels_out {
                self.mfbuf[ch][self.mf_size..(self.mf_size + chunk)].fill(0.0);
            }
            self.advance_and_encode(chunk, out);
            let emitted = (self.frame_number - prev_frame) as isize;
            if emitted > 0 {
                frames_left -= emitted;
            }
        }

        self.mf_samples_to_encode = 0;

        self.bitstream.flush_bitstream(
            &mut self.reservoir,
            &mut self.side_info,
            self.last_bitrate_index,
            self.last_padding,
        );
        self.drain_audio_bytes(out);

        Ok(out.len() - start_len)
    }

    /// Flushes the MP3 bit reservoir into `out` while preserving PCM and MDCT filterbank continuity
    /// for seamless gapless segment boundaries (`lame.c:lame_encode_flush_nogap`).
    pub fn flush_nogap(&mut self, out: &mut Vec<u8>) -> usize {
        let start_len = out.len();
        self.bitstream.flush_bitstream(
            &mut self.reservoir,
            &mut self.side_info,
            self.last_bitrate_index,
            self.last_padding,
        );
        self.drain_audio_bytes(out);
        out.len() - start_len
    }

    /// Synthesizes the finalized Xing / Info + LAME 3.100 gapless header frame after [`LameEncoder::flush`].
    ///
    /// When `EncoderConfig::write_xing_lame_tag` is `true`, the encoder writes a placeholder frame of
    /// identical length at byte `0` of the stream; overwrite `&mut mp3_bytes[..tag.len()]` with this
    /// returned slice (or call [`LameEncoder::patch_xing_lame_tag_in_place`]).
    pub fn xing_lame_header_frame(&self) -> Option<Vec<u8>> {
        self.xing.build_tag_frame(
            &self.config,
            self.version,
            self.quantizer.qcfg.noise_shaping,
            self.psy.tuning.use_safe_joint_stereo,
            ENCDELAY,
            self.encoder_padding,
        )
    }

    /// Overwrites the leading placeholder frame in `mp3_stream` with the finalized Xing/LAME gapless tag.
    ///
    /// Returns `true` if `write_xing_lame_tag` was enabled and `mp3_stream` was updated.
    pub fn patch_xing_lame_tag_in_place(&self, mp3_stream: &mut [u8]) -> bool {
        if let Some(tag) = self.xing_lame_header_frame() {
            if mp3_stream.len() >= tag.len() {
                mp3_stream[..tag.len()].copy_from_slice(&tag);
                return true;
            }
        }
        false
    }

    fn emit_pending_xing_placeholder(&mut self, out: &mut Vec<u8>) {
        if let Some(dummy) = self.pending_xing_placeholder.take() {
            self.bitstream.add_dummy_bytes(&dummy);
            let _ = self.bitstream.take_completed_bytes(out);
        }
    }

    fn drain_audio_bytes(&mut self, out: &mut Vec<u8>) {
        let audio_start = out.len();
        let written = self.bitstream.take_completed_bytes(out);
        if written > 0 {
            self.xing.record_audio_bytes(&out[audio_start..]);
        }
    }

    fn advance_and_encode(&mut self, n_out: usize, out: &mut Vec<u8>) {
        self.mf_size += n_out;
        if self.mf_samples_to_encode < 1 {
            self.mf_samples_to_encode = (ENCDELAY + POSTDELAY) as isize;
        }
        self.mf_samples_to_encode += n_out as isize;

        let spf = self.version.samples_per_frame();
        while self.mf_size >= self.mf_needed {
            self.encode_one_mp3_frame(out);
            self.mf_size -= spf;
            self.mf_samples_to_encode -= spf as isize;
            for ch in 0..self.channels_out {
                self.mfbuf[ch].copy_within(spf..(spf + self.mf_size), 0);
            }
        }
    }

    fn encode_one_mp3_frame(&mut self, out: &mut Vec<u8>) {
        let spf = self.version.samples_per_frame();

        // Prime polyphase/MDCT filterbank on the very first frame (`encoder.c:lame_encode_frame_init`)
        if !self.frame_primed {
            self.frame_primed = true;
            let mut prime0 = [0.0_f32; 286 + 1152 + 576];
            let mut prime1 = [0.0_f32; 286 + 1152 + 576];
            let total_prime = 286 + 576 * (1 + self.mode_gr);
            let mut j = 0usize;
            for i in spf..total_prime {
                prime0[i] = self.mfbuf[0][j];
                if self.channels_out == 2 {
                    prime1[i] = self.mfbuf[1][j];
                }
                j += 1;
            }
            for gr in 0..self.mode_gr {
                for ch in 0..self.channels_out {
                    self.side_info.tt[gr][ch].block_type = SHORT_TYPE;
                }
            }
            self.mdct.mdct_sub48(
                &prime0,
                &prime1,
                self.channels_out,
                self.mode_gr,
                &mut self.side_info,
            );
        }

        // Fractional slot padding (`encoder.c:348-352`)
        let mut padding = false;
        self.slot_lag -= self.frac_spf;
        if self.slot_lag < 0 {
            self.slot_lag += i64::from(self.config.sample_rate_hz);
            padding = true;
        }

        // Stage 1: Psychoacoustics (`L3psycho_anal_vbr`)
        let dummy_psy = GranulePsyResult {
            masking_lr: [PsyRatio::default(); 2],
            masking_ms: [PsyRatio::default(); 2],
            pe_lr: [0.0; 2],
            pe_ms: [0.0; 2],
            tot_ener: [0.0; 4],
            ms_ener_ratio: 0.0,
            block_type: [0; 2],
        };
        let mut psy_res = [dummy_psy; 2];
        for (gr, slot) in psy_res.iter_mut().enumerate().take(self.mode_gr) {
            let off = 576 + gr * 576 - FFTOFFSET;
            *slot = self
                .psy
                .analyze_granule(gr, &self.mfbuf[0][off..], &self.mfbuf[1][off..]);
            for ch in 0..self.channels_out {
                self.side_info.tt[gr][ch].block_type = slot.block_type[ch];
                self.side_info.tt[gr][ch].mixed_block_flag = 0;
            }
        }
        self.psy.adjust_ath();

        // Stage 2: Polyphase filterbank + 18-pt/6-pt MDCT + aliasing reduction
        self.mdct.mdct_sub48(
            &self.mfbuf[0],
            &self.mfbuf[1],
            self.channels_out,
            self.mode_gr,
            &mut self.side_info,
        );

        // Stage 3: Mid/Side vs Left/Right stereo decision
        let mode_ext = self.psy.decide_ms_mode(&psy_res[..self.mode_gr]);
        let (ratio, pe) = if mode_ext == MPG_MD_MS_LR {
            (
                [psy_res[0].masking_ms, psy_res[1].masking_ms],
                [psy_res[0].pe_ms, psy_res[1].pe_ms],
            )
        } else {
            (
                [psy_res[0].masking_lr, psy_res[1].masking_lr],
                [psy_res[0].pe_lr, psy_res[1].pe_lr],
            )
        };
        let ms_ener_ratio = [psy_res[0].ms_ener_ratio, psy_res[1].ms_ener_ratio];

        // Stage 4: Two-loop / VBR rate-distortion quantization
        let bitrate_idx = match self.config.rate_mode {
            RateMode::Cbr { .. } => {
                self.quantizer.cbr_iteration_loop(
                    &self.sfb,
                    &self.ath_tables,
                    self.psy.ath.adjust_factor,
                    &mut self.reservoir,
                    &mut self.side_info,
                    self.cbr_bitrate_index,
                    padding,
                    mode_ext,
                    &pe,
                    &ms_ener_ratio,
                    &ratio,
                );
                self.cbr_bitrate_index
            }
            RateMode::Abr { target_kbps } => self.quantizer.abr_iteration_loop(
                &self.sfb,
                &self.ath_tables,
                self.psy.ath.adjust_factor,
                &mut self.reservoir,
                &mut self.side_info,
                target_kbps,
                padding,
                mode_ext,
                &pe,
                &ms_ener_ratio,
                &ratio,
            ),
            RateMode::Vbr { .. } => vbr_new_iteration_loop(
                &mut self.quantizer,
                &self.sfb,
                &self.ath_tables,
                self.psy.ath.adjust_factor,
                &mut self.reservoir,
                &mut self.side_info,
                padding,
                mode_ext,
                &pe,
                &ratio,
            ),
        };

        // Stage 5: Bitstream formatting & reservoir verification
        self.xing.record_frame(self.version, bitrate_idx);
        self.bitstream.format_bitstream(
            &self.sfb,
            &mut self.reservoir,
            &mut self.side_info,
            bitrate_idx,
            padding,
            mode_ext,
        );

        self.last_bitrate_index = bitrate_idx;
        self.last_padding = padding;
        self.frame_number += 1;

        self.drain_audio_bytes(out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::xing::parse_xing_lame_frame;
    use std::f64::consts::PI;

    #[test]
    fn validates_default_broadcast_config() {
        let enc =
            LameEncoder::new(EncoderConfig::default()).expect("default 48 kHz 192 kbps valid");
        assert_eq!(enc.mpeg_version(), MpegVersion::Mpeg1);
        assert_eq!(enc.mpeg_version().samples_per_frame(), 1152);
    }

    #[test]
    fn rejects_invalid_cbr_bitrate_for_mpeg1() {
        let cfg = EncoderConfig {
            sample_rate_hz: 48_000,
            rate_mode: RateMode::Cbr { kbps: 144 },
            ..EncoderConfig::default()
        };
        assert!(matches!(
            LameEncoder::new(cfg),
            Err(EncodeError::InvalidBitrate {
                version: MpegVersion::Mpeg1,
                kbps: 144
            })
        ));
    }

    #[test]
    fn encodes_cbr_stream_with_exact_frame_lengths_and_valid_sync_headers() {
        let mut enc = LameEncoder::new(EncoderConfig {
            sample_rate_hz: 48_000,
            channel_mode: ChannelMode::JointStereo,
            rate_mode: RateMode::Cbr { kbps: 192 },
            quality: 2,
            write_xing_lame_tag: false,
        })
        .unwrap();

        let num_frames_pcm = 48_000 / 2; // 0.5 s = 24,000 stereo samples
        let mut pcm = Vec::with_capacity(num_frames_pcm * 2);
        for i in 0..num_frames_pcm {
            let t = (i as f64) / 48_000.0;
            let l = (0.45 * (2.0 * PI * 440.0 * t).sin()
                + 0.25 * (2.0 * PI * 880.0 * t).sin()) as f32;
            let r = (0.45 * (2.0 * PI * 440.0 * t).sin()
                + 0.25 * (2.0 * PI * 659.25 * t).sin()) as f32;
            pcm.push(l);
            pcm.push(r);
        }

        let mut mp3 = Vec::new();
        enc.encode_interleaved_f32(&pcm, &mut mp3).unwrap();
        enc.flush(&mut mp3).unwrap();

        // At 48 kHz 192 kbps, every MPEG-1 Layer III frame is strictly 576 bytes!
        assert!(!mp3.is_empty());
        assert_eq!(mp3.len() % 576, 0);
        assert_eq!(mp3.len() / 576, enc.frames_encoded() as usize);
        for chunk in mp3.chunks_exact(576) {
            assert_eq!(chunk[0], 0xff);
            assert_eq!(chunk[1] & 0xfe, 0xfa); // MPEG-1 Layer III sync
        }
    }

    #[test]
    fn emits_valid_xing_lame_3100_gapless_header_with_verified_crc16() {
        let mut enc = LameEncoder::new(EncoderConfig {
            sample_rate_hz: 44_100,
            channel_mode: ChannelMode::JointStereo,
            rate_mode: RateMode::Vbr { quality: 2 },
            quality: 2,
            write_xing_lame_tag: true,
        })
        .unwrap();

        let n_samples = 12_345usize;
        let mut left = vec![0.0_f32; n_samples];
        let mut right = vec![0.0_f32; n_samples];
        for i in 0..n_samples {
            let t = (i as f64) / 44_100.0;
            left[i] = (0.5 * (2.0 * PI * 523.25 * t).sin()) as f32;
            right[i] = (0.5 * (2.0 * PI * 659.25 * t).sin()) as f32;
        }

        let mut mp3 = Vec::new();
        enc.encode_planar_f32(&left, &right, &mut mp3).unwrap();
        enc.flush(&mut mp3).unwrap();
        assert!(enc.patch_xing_lame_tag_in_place(&mut mp3));

        let parsed = parse_xing_lame_frame(&mp3).expect("valid Xing/LAME header at offset 0");
        assert!(parsed.is_vbr_xing);
        assert!(parsed.crc_valid, "LAME Info Tag CRC-16 mismatch");
        assert_eq!(&parsed.encoder_version, b"LAME3.100");
        assert_eq!(parsed.sample_rate_hz, 44_100);
        assert_eq!(parsed.total_frames, enc.frames_encoded() as u32);
        assert_eq!(parsed.total_bytes as usize, mp3.len());
        assert_eq!(usize::from(parsed.enc_delay), ENCDELAY);
        assert_eq!(usize::from(parsed.enc_padding), enc.encoder_padding());

        // Total decoded PCM span minus (enc_delay + enc_padding) must equal exact input sample count!
        let total_frame_pcm = (parsed.total_frames as usize) * 1152;
        assert_eq!(
            total_frame_pcm - usize::from(parsed.enc_delay) - usize::from(parsed.enc_padding),
            n_samples
        );
    }
}
