// SPDX-License-Identifier: GPL-3.0-or-later
// Port of LAME 3.100 `VbrTag.c`: Xing / Info VBR seek header, 9-byte `LAME3.100` tag,
// 24-bit gapless `enc_delay` + `enc_padding` descriptor, and reflected CRC-16/ARC verification.

use crate::{ChannelMode, EncoderConfig, MpegVersion, RateMode};
use crate::tables::{BITRATE_TABLE, SAMPLERATE_TABLE, bitrate_index, sample_rate_indices};

const FRAMES_FLAG: u32 = 0x0001;
const BYTES_FLAG: u32 = 0x0002;
const TOC_FLAG: u32 = 0x0004;
const VBR_SCALE_FLAG: u32 = 0x0008;

const NUMTOCENTRIES: usize = 100;
const LAMEHEADERSIZE: usize = 36 + 4 + 4 + 4 + 4 + 100 + 4; // Xing (120) + LAME ext (36) = 156 bytes

const XING_BITRATE1: u16 = 128;
const XING_BITRATE2: u16 = 64;
const XING_BITRATE25: u16 = 32;

const fn build_crc16_arc_table() -> [u16; 256] {
    let mut table = [0u16; 256];
    let mut i = 0usize;
    while i < 256 {
        let mut crc = i as u16;
        let mut bit = 0;
        while bit < 8 {
            if (crc & 1) != 0 {
                crc = (crc >> 1) ^ 0xA001;
            } else {
                crc >>= 1;
            }
            bit += 1;
        }
        table[i] = crc;
        i += 1;
    }
    table
}

const CRC16_ARC_TABLE: [u16; 256] = build_crc16_arc_table();

/// Updates LAME's reflected CRC-16 (`0xA001` / reflected `0x8005`) over `bytes` (`VbrTag.c:CRC_update_lookup`).
#[inline]
pub fn crc16_lame_update(mut crc: u16, bytes: &[u8]) -> u16 {
    for &b in bytes {
        let idx = ((crc as u8) ^ b) as usize;
        crc = (crc >> 8) ^ CRC16_ARC_TABLE[idx];
    }
    crc
}

/// Parsed Xing / Info + LAME 3.100 gapless header metadata (`VbrTag.h:VBRTAGDATA`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ParsedXingLameTag {
    /// `true` if `"Xing"` (VBR/ABR), `false` if `"Info"` (CBR).
    pub is_vbr_xing: bool,
    /// Decoded sample rate in Hz.
    pub sample_rate_hz: u32,
    /// Total number of audio MP3 frames (excluding the Xing/Info tag frame itself).
    pub total_frames: u32,
    /// Total stream byte count (including the Xing/Info tag frame).
    pub total_bytes: u32,
    /// VBR quality scale (`0..=100`).
    pub vbr_scale: u32,
    /// 100-entry seek Table of Contents (`0..=255`).
    pub toc: [u8; NUMTOCENTRIES],
    /// 9-byte encoder version string (e.g. `"LAME3.100"`).
    pub encoder_version: [u8; 9],
    /// Gapless encoder delay in samples (`0..=4095`, LAME default `576`).
    pub enc_delay: u16,
    /// Gapless trailing padding in samples (`0..=4095`).
    pub enc_padding: u16,
    /// Audio payload CRC-16 stored in the LAME tag.
    pub music_crc: u16,
    /// LAME tag CRC-16 stored in the final 2 bytes of the LAME extension.
    pub info_tag_crc: u16,
    /// Whether `info_tag_crc` matches the recomputed CRC-16 over `frame[0..crc_offset]`.
    pub crc_valid: bool,
}

/// Streaming accumulator for Xing TOC seek points and LAME music CRC-16 (`VBR_seek_info_t`).
#[derive(Debug, Clone)]
pub struct XingState {
    enabled: bool,
    tag_frame_size: usize,
    tag_bitrate_index: usize,
    sideinfo_len: usize,
    num_frames: u32,
    audio_bytes_written: usize,
    music_crc: u16,
    sum_kbps: i32,
    seen: usize,
    want: usize,
    pos: usize,
    bag: Vec<i32>,
}

impl XingState {
    /// Initializes Xing/LAME header state and returns the silent placeholder frame bytes if enabled (`InitVbrTag`).
    pub fn new(
        config: &EncoderConfig,
        version: MpegVersion,
        sideinfo_len: usize,
    ) -> (Self, Option<Vec<u8>>) {
        if !config.write_xing_lame_tag {
            return (
                Self {
                    enabled: false,
                    tag_frame_size: 0,
                    tag_bitrate_index: 0,
                    sideinfo_len,
                    num_frames: 0,
                    audio_bytes_written: 0,
                    music_crc: 0,
                    sum_kbps: 0,
                    seen: 0,
                    want: 1,
                    pos: 0,
                    bag: Vec::new(),
                },
                None,
            );
        }

        let kbps_header = match config.rate_mode {
            RateMode::Cbr { kbps } => kbps,
            RateMode::Abr { .. } | RateMode::Vbr { .. } => match version {
                MpegVersion::Mpeg1 => XING_BITRATE1,
                MpegVersion::Mpeg2 => XING_BITRATE2,
                MpegVersion::Mpeg2_5 => XING_BITRATE25,
            },
        };

        let tag_bitrate_index =
            bitrate_index(version, kbps_header).unwrap_or(1);
        let mult = if version == MpegVersion::Mpeg1 { 2 } else { 1 };
        let total_frame_size =
            ((mult * 72_000 * usize::from(kbps_header)) / (config.sample_rate_hz as usize)).max(1);

        if total_frame_size < sideinfo_len + LAMEHEADERSIZE || total_frame_size > 2880 {
            return (
                Self {
                    enabled: false,
                    tag_frame_size: 0,
                    tag_bitrate_index: 0,
                    sideinfo_len,
                    num_frames: 0,
                    audio_bytes_written: 0,
                    music_crc: 0,
                    sum_kbps: 0,
                    seen: 0,
                    want: 1,
                    pos: 0,
                    bag: Vec::new(),
                },
                None,
            );
        }

        let state = Self {
            enabled: true,
            tag_frame_size: total_frame_size,
            tag_bitrate_index,
            sideinfo_len,
            num_frames: 0,
            audio_bytes_written: 0,
            music_crc: 0,
            sum_kbps: 0,
            seen: 0,
            want: 1,
            pos: 0,
            bag: vec![0; 400],
        };

        let mut dummy = vec![0u8; total_frame_size];
        write_lame_tag_frame_header(config, version, tag_bitrate_index, &mut dummy);
        (state, Some(dummy))
    }

    /// Whether a Xing/LAME header frame is active for this stream.
    pub const fn is_enabled(&self) -> bool {
        self.enabled
    }

    /// Byte size of the reserved Xing/LAME header frame at the start of the stream (`0` if disabled).
    pub const fn tag_frame_size(&self) -> usize {
        self.tag_frame_size
    }

    /// Records one encoded audio frame's bitrate for the 100-entry Xing seek TOC (`AddVbrFrame`).
    pub fn record_frame(&mut self, version: MpegVersion, br_index: usize) {
        if !self.enabled {
            return;
        }
        let ver_idx = match version {
            MpegVersion::Mpeg2 => 0,
            MpegVersion::Mpeg1 => 1,
            MpegVersion::Mpeg2_5 => 2,
        };
        let kbps = BITRATE_TABLE[ver_idx][br_index];
        self.num_frames = self.num_frames.saturating_add(1);
        self.sum_kbps += kbps;
        self.seen += 1;

        if self.seen < self.want {
            return;
        }
        if self.pos < self.bag.len() {
            self.bag[self.pos] = self.sum_kbps;
            self.pos += 1;
            self.seen = 0;
        }
        if self.pos == self.bag.len() {
            let len = self.bag.len();
            let mut i = 1usize;
            while i < len {
                self.bag[i / 2] = self.bag[i];
                i += 2;
            }
            self.want *= 2;
            self.pos /= 2;
        }
    }

    /// Updates `audio_bytes_written` and `music_crc` over newly emitted audio MP3 bytes (`copy_buffer`).
    pub fn record_audio_bytes(&mut self, audio_bytes: &[u8]) {
        if !self.enabled || audio_bytes.is_empty() {
            return;
        }
        self.music_crc = crc16_lame_update(self.music_crc, audio_bytes);
        self.audio_bytes_written += audio_bytes.len();
    }

    /// Synthesizes the finalized `TotalFrameSize`-byte Xing/Info + LAME 3.100 gapless tag frame (`lame_get_lametag_frame`).
    pub fn build_tag_frame(
        &self,
        config: &EncoderConfig,
        version: MpegVersion,
        noise_shaping: u8,
        safe_joint: bool,
        enc_delay: usize,
        enc_padding: usize,
    ) -> Option<Vec<u8>> {
        if !self.enabled || self.pos == 0 {
            return None;
        }

        let mut buffer = vec![0u8; self.tag_frame_size];
        write_lame_tag_frame_header(config, version, self.tag_bitrate_index, &mut buffer);

        let mut toc = [0u8; NUMTOCENTRIES];
        if self.sum_kbps > 0 {
            for (i, slot) in toc.iter_mut().enumerate().skip(1) {
                let frac = (i as f32) / (NUMTOCENTRIES as f32);
                let indx = ((frac * (self.pos as f32)).floor() as usize).min(self.pos - 1);
                let act = self.bag[indx] as f32;
                let seek_pt = ((256.0 * act / (self.sum_kbps as f32)) as i32).clamp(0, 255) as u8;
                *slot = seek_pt;
            }
        }

        let mut idx = self.sideinfo_len;
        let magic = match config.rate_mode {
            RateMode::Cbr { .. } => b"Info",
            RateMode::Abr { .. } | RateMode::Vbr { .. } => b"Xing",
        };
        buffer[idx..(idx + 4)].copy_from_slice(magic);
        idx += 4;

        let flags = FRAMES_FLAG | BYTES_FLAG | TOC_FLAG | VBR_SCALE_FLAG;
        buffer[idx..(idx + 4)].copy_from_slice(&flags.to_be_bytes());
        idx += 4;

        buffer[idx..(idx + 4)].copy_from_slice(&self.num_frames.to_be_bytes());
        idx += 4;

        let stream_size = (self.audio_bytes_written + self.tag_frame_size) as u32;
        buffer[idx..(idx + 4)].copy_from_slice(&stream_size.to_be_bytes());
        idx += 4;

        buffer[idx..(idx + NUMTOCENTRIES)].copy_from_slice(&toc);
        idx += NUMTOCENTRIES;

        // VBR quality scale (`100 - 10 * VBR_q - quality`)
        let vbr_q = match config.rate_mode {
            RateMode::Vbr { quality } => i32::from(quality),
            RateMode::Cbr { .. } | RateMode::Abr { .. } => 4,
        };
        let n_quality = (100 - 10 * vbr_q - i32::from(config.quality)).max(0) as u32;
        buffer[idx..(idx + 4)].copy_from_slice(&n_quality.to_be_bytes());
        idx += 4;

        // 9-byte fixed encoder version string ("LAME3.100")
        buffer[idx..(idx + 9)].copy_from_slice(b"LAME3.100");
        idx += 9;

        // Info tag revision (0) + VBR method (1 = CBR, 2 = ABR, 4 = vbr_mtrh)
        let vbr_method: u8 = match config.rate_mode {
            RateMode::Cbr { .. } => 1,
            RateMode::Abr { .. } => 2,
            RateMode::Vbr { .. } => 4,
        };
        buffer[idx] = vbr_method;
        idx += 1;

        // Lowpass filter value in 100 Hz units (0 = full bandwidth / unconfigured)
        buffer[idx] = 0;
        idx += 1;

        // Peak signal amplitude (4 bytes) + Radio ReplayGain (2) + Audiophile ReplayGain (2)
        idx += 8;

        // Encoding flags: ATHtype (4) | nspsytune (1 << 4) | safejoint ((safe_joint as u8) << 5)
        let enc_flags: u8 = 4 | (1 << 4) | (u8::from(safe_joint) << 5);
        buffer[idx] = enc_flags;
        idx += 1;

        // ABR target / CBR bitrate / VBR min bitrate (capped at 255)
        let abr_byte: u8 = match config.rate_mode {
            RateMode::Cbr { kbps } => kbps.min(255) as u8,
            RateMode::Abr { target_kbps } => target_kbps.min(255) as u8,
            RateMode::Vbr { .. } => match version {
                MpegVersion::Mpeg1 => 32,
                MpegVersion::Mpeg2 | MpegVersion::Mpeg2_5 => 8,
            },
        };
        buffer[idx] = abr_byte;
        idx += 1;

        // 24-bit gapless `enc_delay` (12 bits) + `enc_padding` (12 bits)
        let delay12 = enc_delay.min(0x0fff) as u32;
        let pad12 = enc_padding.min(0x0fff) as u32;
        buffer[idx] = (delay12 >> 4) as u8;
        buffer[idx + 1] = (((delay12 & 0x0f) << 4) | (pad12 >> 8)) as u8;
        buffer[idx + 2] = (pad12 & 0xff) as u8;
        idx += 3;

        // Misc byte: noise_shaping (2 bits) | stereo_mode (3 bits) | non_optimal (1 bit) | source_freq (2 bits)
        let stereo_mode: u8 = match config.channel_mode {
            ChannelMode::Mono => 0,
            ChannelMode::Stereo => 1,
            ChannelMode::JointStereo => 3,
        };
        let source_freq: u8 = if config.sample_rate_hz <= 32_000 {
            0
        } else if config.sample_rate_hz == 48_000 {
            2
        } else {
            1
        };
        let non_optimal = u8::from(config.sample_rate_hz <= 32_000);
        buffer[idx] = (noise_shaping & 0x03)
            | (stereo_mode << 2)
            | (non_optimal << 5)
            | (source_freq << 6);
        idx += 1;

        // MP3 gain (1 byte) + Preset surround info (2 bytes)
        buffer[idx] = 0;
        idx += 1;
        let preset_val: u16 = match config.rate_mode {
            RateMode::Cbr { kbps } => kbps,
            RateMode::Abr { target_kbps } => target_kbps,
            RateMode::Vbr { quality } => 410 + (10 * u16::from(9 - quality.min(9))),
        };
        buffer[idx..(idx + 2)].copy_from_slice(&preset_val.to_be_bytes());
        idx += 2;

        // Music length (4 bytes) + Music CRC-16 (2 bytes)
        buffer[idx..(idx + 4)].copy_from_slice(&stream_size.to_be_bytes());
        idx += 4;
        buffer[idx..(idx + 2)].copy_from_slice(&self.music_crc.to_be_bytes());
        idx += 2;

        // Info tag CRC-16 over `buffer[0..idx]`
        let tag_crc = crc16_lame_update(0, &buffer[..idx]);
        buffer[idx..(idx + 2)].copy_from_slice(&tag_crc.to_be_bytes());

        Some(buffer)
    }
}

fn write_lame_tag_frame_header(
    config: &EncoderConfig,
    version: MpegVersion,
    bitrate_idx: usize,
    buffer: &mut [u8],
) {
    let (_, sr_idx) = sample_rate_indices(config.sample_rate_hz).expect("validated sample rate");
    let mode_bits: u8 = match config.channel_mode {
        ChannelMode::Stereo => 0,
        ChannelMode::JointStereo => 1,
        ChannelMode::Mono => 3,
    };

    buffer[0] = 0xff;
    buffer[1] = match version {
        MpegVersion::Mpeg1 => 0xfb,   // 0xfff sync, MPEG-1, Layer III, no CRC (LAME VbrTag uses 0xfa or 0xfb; 0xfb = protection_bit=1)
        MpegVersion::Mpeg2 => 0xf3,   // 0xfff sync, MPEG-2, Layer III, no CRC
        MpegVersion::Mpeg2_5 => 0xe3, // 0xffe sync, MPEG-2.5, Layer III, no CRC
    };
    buffer[2] = ((bitrate_idx as u8) << 4) | (sr_idx << 2);
    buffer[3] = (mode_bits << 6) | 0x04; // original = 1
}

/// Parses and validates a Xing / Info + LAME 3.100 gapless header frame (`VbrTag.c:GetVbrTag`).
pub fn parse_xing_lame_frame(buf: &[u8]) -> Option<ParsedXingLameTag> {
    if buf.len() < 4 || buf[0] != 0xff {
        return None;
    }
    let layer = (buf[1] >> 1) & 0x03;
    if layer != 0x01 {
        return None;
    }
    let h_id = usize::from((buf[1] >> 3) & 1);
    let h_sr_index = usize::from((buf[2] >> 2) & 3);
    if h_sr_index >= 3 {
        return None;
    }
    let h_mode = (buf[3] >> 6) & 3;
    let sample_rate_hz = if (buf[1] >> 4) == 0x0e {
        SAMPLERATE_TABLE[2][h_sr_index] as u32
    } else {
        SAMPLERATE_TABLE[h_id][h_sr_index] as u32
    };

    let sideinfo_len = if h_id == 1 {
        if h_mode != 3 { 36 } else { 21 }
    } else if h_mode != 3 {
        21
    } else {
        13
    };

    if buf.len() < sideinfo_len + 8 {
        return None;
    }
    let magic = &buf[sideinfo_len..(sideinfo_len + 4)];
    let is_vbr_xing = match magic {
        b"Xing" => true,
        b"Info" => false,
        _ => return None,
    };

    let mut pos = sideinfo_len + 4;
    let flags = u32::from_be_bytes(buf[pos..(pos + 4)].try_into().ok()?);
    pos += 4;

    let mut total_frames = 0;
    if (flags & FRAMES_FLAG) != 0 {
        total_frames = u32::from_be_bytes(buf[pos..(pos + 4)].try_into().ok()?);
        pos += 4;
    }

    let mut total_bytes = 0;
    if (flags & BYTES_FLAG) != 0 {
        total_bytes = u32::from_be_bytes(buf[pos..(pos + 4)].try_into().ok()?);
        pos += 4;
    }

    let mut toc = [0u8; NUMTOCENTRIES];
    if (flags & TOC_FLAG) != 0 {
        if buf.len() < pos + NUMTOCENTRIES {
            return None;
        }
        toc.copy_from_slice(&buf[pos..(pos + NUMTOCENTRIES)]);
        pos += NUMTOCENTRIES;
    }

    let mut vbr_scale = 0;
    if (flags & VBR_SCALE_FLAG) != 0 {
        vbr_scale = u32::from_be_bytes(buf[pos..(pos + 4)].try_into().ok()?);
        pos += 4;
    }

    if buf.len() < pos + 36 {
        return None;
    }
    let mut encoder_version = [0u8; 9];
    encoder_version.copy_from_slice(&buf[pos..(pos + 9)]);

    let delay_pos = pos + 21;
    let enc_delay = (u16::from(buf[delay_pos]) << 4) | u16::from(buf[delay_pos + 1] >> 4);
    let enc_padding =
        (u16::from(buf[delay_pos + 1] & 0x0f) << 8) | u16::from(buf[delay_pos + 2]);

    let music_crc = u16::from_be_bytes([buf[pos + 32], buf[pos + 33]]);
    let info_tag_crc = u16::from_be_bytes([buf[pos + 34], buf[pos + 35]]);
    let computed_crc = crc16_lame_update(0, &buf[..(pos + 34)]);

    Some(ParsedXingLameTag {
        is_vbr_xing,
        sample_rate_hz,
        total_frames,
        total_bytes,
        vbr_scale,
        toc,
        encoder_version,
        enc_delay,
        enc_padding,
        music_crc,
        info_tag_crc,
        crc_valid: computed_crc == info_tag_crc,
    })
}
