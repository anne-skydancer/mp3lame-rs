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
    /// Stage not yet ported in the current milestone.
    UnimplementedStage(&'static str),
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
            Self::UnimplementedStage(stage) => {
                write!(f, "encoder stage not yet ported: {stage}")
            }
        }
    }
}

impl std::error::Error for EncodeError {}

const MPEG1_BITRATES: [u16; 14] = [
    32, 40, 48, 56, 64, 80, 96, 112, 128, 160, 192, 224, 256, 320,
];
const MPEG2_BITRATES: [u16; 14] = [8, 16, 24, 32, 40, 48, 56, 64, 80, 96, 112, 128, 144, 160];

/// Safe pure-Rust LAME Layer III encoder instance.
#[derive(Debug)]
pub struct LameEncoder {
    config: EncoderConfig,
    version: MpegVersion,
}

impl LameEncoder {
    /// Validates `config` and constructs a new encoder state.
    pub fn new(config: EncoderConfig) -> Result<Self, EncodeError> {
        let version = MpegVersion::from_sample_rate(config.sample_rate_hz)
            .ok_or(EncodeError::UnsupportedSampleRate(config.sample_rate_hz))?;

        if config.quality > 9 {
            return Err(EncodeError::InvalidQuality(config.quality));
        }

        match config.rate_mode {
            RateMode::Cbr { kbps } => {
                let valid = match version {
                    MpegVersion::Mpeg1 => MPEG1_BITRATES.contains(&kbps),
                    MpegVersion::Mpeg2 | MpegVersion::Mpeg2_5 => MPEG2_BITRATES.contains(&kbps),
                };
                if !valid {
                    return Err(EncodeError::InvalidBitrate { version, kbps });
                }
            }
            RateMode::Abr { target_kbps } => {
                if !(8..=320).contains(&target_kbps) {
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

        Ok(Self { config, version })
    }

    /// Returns the active encoder configuration.
    pub fn config(&self) -> &EncoderConfig {
        &self.config
    }

    /// Returns the MPEG version derived from the sample rate.
    pub const fn mpeg_version(&self) -> MpegVersion {
        self.version
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validates_default_broadcast_config() {
        let enc = LameEncoder::new(EncoderConfig::default()).expect("default 48 kHz 192 kbps valid");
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
}
