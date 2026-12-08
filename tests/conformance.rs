// SPDX-License-Identifier: GPL-3.0-or-later
// End-to-end MPEG-1 / MPEG-2 / MPEG-2.5 Layer III decoder round-trip, waveform SNR,
// harpsichord transient pre-echo, gapless Xing/LAME trimming, and rate-control conformance suite.

use std::f64::consts::PI;
use std::io::Cursor;

use mp3lame_rs::tables::{DECDELAY, ENCDELAY};
use mp3lame_rs::{ChannelMode, EncoderConfig, LameEncoder, RateMode};
use symphonia::core::codecs::audio::AudioDecoderOptions;
use symphonia::core::errors::Error as SymphoniaError;
use symphonia::core::formats::{FormatOptions, probe::Hint};
use symphonia::core::io::MediaSourceStream;
use symphonia::core::meta::MetadataOptions;

struct DecodedMp3 {
    sample_rate_hz: u32,
    channels: usize,
    interleaved: Vec<f32>,
    decode_errors: usize,
}

fn decode_mp3_bytes(mp3_bytes: Vec<u8>) -> DecodedMp3 {
    let mut hint = Hint::new();
    hint.with_extension("mp3");

    let mss = MediaSourceStream::new(Box::new(Cursor::new(mp3_bytes)), Default::default());
    let mut format = symphonia::default::get_probe()
        .probe(&hint, mss, FormatOptions::default(), MetadataOptions::default())
        .expect("Symphonia MP3 probe must succeed");

    let (track_id, audio_params) = format
        .tracks()
        .iter()
        .find_map(|t| {
            t.codec_params
                .as_ref()
                .and_then(|cp| cp.audio().cloned())
                .map(|ap| (t.id, ap))
        })
        .expect("MP3 stream must contain an audio track");

    let mut decoder = symphonia::default::get_codecs()
        .make_audio_decoder(&audio_params, &AudioDecoderOptions::default())
        .expect("Symphonia MP3 decoder init must succeed");

    let mut interleaved = Vec::new();
    let mut chunk = Vec::new();
    let mut sample_rate_hz = 0_u32;
    let mut channels = 0_usize;
    let mut decode_errors = 0_usize;

    loop {
        let packet = match format.next_packet() {
            Ok(Some(pkt)) => pkt,
            Ok(None) => break,
            Err(SymphoniaError::IoError(ref e))
                if e.kind() == std::io::ErrorKind::UnexpectedEof =>
            {
                break;
            }
            Err(e) => panic!("unexpected MP3 demux error: {e}"),
        };
        if packet.track_id != track_id {
            continue;
        }
        match decoder.decode(&packet) {
            Ok(decoded) => {
                if decoded.is_empty() {
                    continue;
                }
                sample_rate_hz = decoded.spec().rate();
                channels = decoded.num_planes();
                chunk.clear();
                decoded.copy_to_vec_interleaved::<f32>(&mut chunk);
                interleaved.extend_from_slice(&chunk);
            }
            Err(SymphoniaError::DecodeError(_)) => {
                decode_errors += 1;
            }
            Err(e) => panic!("unexpected MP3 frame decode failure: {e}"),
        }
    }

    DecodedMp3 {
        sample_rate_hz,
        channels,
        interleaved,
        decode_errors,
    }
}

/// Computes optimal aligned waveform SNR (in dB) around `ENCDELAY + DECDELAY` (`~1104` samples).
fn compute_best_aligned_snr_db(
    orig_interleaved: &[f32],
    dec_interleaved: &[f32],
    channels: usize,
    skip_edge_frames: usize,
) -> (usize, f64) {
    let orig_frames = orig_interleaved.len() / channels;
    let dec_frames = dec_interleaved.len() / channels;
    let expected_delay = ENCDELAY + DECDELAY; // 576 + 528 = 1104

    let mut best_lag = expected_delay;
    let mut best_snr = -100.0_f64;

    for lag in (expected_delay.saturating_sub(96))..=(expected_delay + 96) {
        let start = skip_edge_frames;
        let orig_end = orig_frames.saturating_sub(skip_edge_frames);
        let dec_avail = dec_frames.saturating_sub(lag);
        let end = orig_end.min(dec_avail);
        if end <= start + 256 {
            continue;
        }
        let mut sig_pow = 0.0_f64;
        let mut err_pow = 0.0_f64;

        for f in start..end {
            for ch in 0..channels {
                let s = f64::from(orig_interleaved[f * channels + ch]);
                let d = f64::from(dec_interleaved[(f + lag) * channels + ch]);
                let e = s - d;
                sig_pow += s * s;
                err_pow += e * e;
            }
        }
        if err_pow > 0.0 && sig_pow > 0.0 {
            let snr = 10.0 * (sig_pow / err_pow).log10();
            if snr > best_snr {
                best_snr = snr;
                best_lag = lag;
            }
        }
    }

    (best_lag, best_snr)
}

fn synthesize_orchestral_chord_stereo(sample_rate_hz: u32, duration_sec: f64) -> Vec<f32> {
    let frames = ((sample_rate_hz as f64) * duration_sec) as usize;
    let mut pcm = Vec::with_capacity(frames * 2);

    // Rich C-minor orchestral chord (C3 cello + Eb4 viola + G4 oboe + C5/G5 violin harmonics)
    for i in 0..frames {
        let t = (i as f64) / (sample_rate_hz as f64);
        let env = (t / 0.04).min(1.0) * ((duration_sec - t) / 0.04).clamp(0.0, 1.0);

        let c3 = 0.28 * (2.0 * PI * 130.81 * t).sin() + 0.09 * (2.0 * PI * 261.63 * t).sin();
        let eb4 = 0.22 * (2.0 * PI * 311.13 * t).sin() + 0.06 * (2.0 * PI * 622.25 * t).sin();
        let g4 = 0.22 * (2.0 * PI * 392.00 * t).sin() + 0.07 * (2.0 * PI * 783.99 * t).sin();
        let c5 = 0.16 * (2.0 * PI * 523.25 * t).sin() + 0.05 * (2.0 * PI * 1567.98 * t).sin();

        let left = env * (c3 * 1.1 + eb4 * 0.9 + g4 * 0.8 + c5 * 1.15);
        let right = env * (c3 * 0.9 + eb4 * 1.1 + g4 * 1.15 + c5 * 0.8);
        pcm.push(left as f32);
        pcm.push(right as f32);
    }
    pcm
}

#[test]
fn roundtrip_48khz_orchestral_chord_achieves_high_fidelity_snr_across_cbr_abr_vbr() {
    let pcm = synthesize_orchestral_chord_stereo(48_000, 1.0);

    for (mode, min_snr_db) in [
        (RateMode::Cbr { kbps: 128 }, 18.0),
        (RateMode::Cbr { kbps: 192 }, 24.0),
        (RateMode::Cbr { kbps: 320 }, 28.0),
        (RateMode::Abr { target_kbps: 192 }, 22.0),
        (RateMode::Vbr { quality: 2 }, 22.0),
        (RateMode::Vbr { quality: 0 }, 25.0),
    ] {
        let mut enc = LameEncoder::new(EncoderConfig {
            sample_rate_hz: 48_000,
            channel_mode: ChannelMode::JointStereo,
            rate_mode: mode,
            quality: 2,
            write_xing_lame_tag: false,
        })
        .unwrap();

        let mut mp3 = Vec::new();
        for chunk in pcm.chunks(960 * 2) {
            enc.encode_interleaved_f32(chunk, &mut mp3).unwrap();
        }
        enc.flush(&mut mp3).unwrap();

        let dec = decode_mp3_bytes(mp3);
        assert_eq!(dec.decode_errors, 0, "zero MP3 decode errors allowed ({mode:?})");
        assert_eq!(dec.sample_rate_hz, 48_000);
        assert_eq!(dec.channels, 2);

        let (lag, snr_db) = compute_best_aligned_snr_db(&pcm, &dec.interleaved, 2, 2400);
        assert!(
            (1100..=1110).contains(&lag),
            "expected LAME+synthesis delay near 1105 samples, got {lag} ({mode:?})"
        );
        assert!(
            snr_db >= min_snr_db,
            "mode {mode:?}: expected SNR >= {min_snr_db:.1} dB, got {snr_db:.2} dB (lag={lag})"
        );
    }
}

#[test]
fn vbr_quality_ladder_scales_bitrate_monotonically_without_decode_errors() {
    // Broadband multi-tone + percussive texture so higher VBR quality genuinely demands more bits
    let frames = 44_100;
    let mut pcm = Vec::with_capacity(frames * 2);
    let mut lcg = 0xCAFE_BABE_u32;
    for i in 0..frames {
        let t = (i as f64) / 44_100.0;
        lcg = lcg.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        let hiss = (((lcg >> 8) as f64 / ((1u32 << 24) as f64)) * 2.0 - 1.0) * 0.04;
        let mut s_l = hiss;
        let mut s_r = -hiss;
        for h in 1..=14 {
            let f = 220.0 * (h as f64) * (1.0 + 0.01 * (3.0 * t).sin());
            let amp = 0.35 / (h as f64).sqrt();
            s_l += amp * (2.0 * PI * f * t).sin();
            s_r += amp * (2.0 * PI * (f * 1.003) * t + 0.4).sin();
        }
        pcm.push((s_l * 0.55) as f32);
        pcm.push((s_r * 0.55) as f32);
    }

    let mut sizes = Vec::new();
    for q in [0_u8, 2, 5, 8] {
        let mut enc = LameEncoder::new(EncoderConfig {
            sample_rate_hz: 44_100,
            channel_mode: ChannelMode::JointStereo,
            rate_mode: RateMode::Vbr { quality: q },
            quality: 2,
            write_xing_lame_tag: true,
        })
        .unwrap();

        let mut mp3 = Vec::new();
        enc.encode_interleaved_f32(&pcm, &mut mp3).unwrap();
        enc.flush(&mut mp3).unwrap();
        assert!(enc.patch_xing_lame_tag_in_place(&mut mp3));

        let dec = decode_mp3_bytes(mp3.clone());
        assert_eq!(dec.decode_errors, 0, "decode errors at V{q}");
        sizes.push((q, mp3.len()));
    }

    // V0 > V2 > V5 > V8 byte size ordering
    for pair in sizes.windows(2) {
        assert!(
            pair[0].1 > pair[1].1,
            "expected V{} ({} B) > V{} ({} B)",
            pair[0].0,
            pair[0].1,
            pair[1].0,
            pair[1].1
        );
    }
}

#[test]
fn harpsichord_transient_after_silence_contains_preecho_cleanly() {
    let sr = 48_000usize;
    let onset = 24_000usize; // Sharp attack at exactly t = 0.500 s after digital silence
    let total = 48_000usize;

    let mut pcm = vec![0.0_f32; total * 2];
    for i in onset..total {
        let dt = ((i - onset) as f64) / (sr as f64);
        let decay = (-dt * 18.0).exp();
        // Pluck with bright odd+even upper partials up to 12 kHz
        let mut pluck = 0.0_f64;
        for h in 1..=18 {
            pluck += (1.0 / (h as f64)) * (2.0 * PI * 660.0 * (h as f64) * dt).sin();
        }
        let sample = (0.55 * decay * pluck).clamp(-0.95, 0.95) as f32;
        pcm[i * 2] = sample;
        pcm[i * 2 + 1] = sample * 0.92;
    }

    let mut enc = LameEncoder::new(EncoderConfig {
        sample_rate_hz: 48_000,
        channel_mode: ChannelMode::JointStereo,
        rate_mode: RateMode::Cbr { kbps: 192 },
        quality: 2,
        write_xing_lame_tag: false,
    })
    .unwrap();

    let mut mp3 = Vec::new();
    enc.encode_interleaved_f32(&pcm, &mut mp3).unwrap();
    enc.flush(&mut mp3).unwrap();

    let dec = decode_mp3_bytes(mp3);
    assert_eq!(dec.decode_errors, 0);

    let dec_onset = onset + ENCDELAY + DECDELAY;
    // Measure RMS in the quiet pre-attack zone `[dec_onset - 2000 .. dec_onset - 256]`
    // vs the post-attack zone `[dec_onset .. dec_onset + 2000]`!
    let mut pre_sq = 0.0_f64;
    let pre_start = dec_onset - 2000;
    let pre_end = dec_onset - 256;
    for f in pre_start..pre_end {
        let v = f64::from(dec.interleaved[f * 2]);
        pre_sq += v * v;
    }
    let pre_rms = (pre_sq / ((pre_end - pre_start) as f64)).sqrt();

    let mut post_sq = 0.0_f64;
    for f in dec_onset..(dec_onset + 2000) {
        let v = f64::from(dec.interleaved[f * 2]);
        post_sq += v * v;
    }
    let post_rms = (post_sq / 2000.0).sqrt();

    assert!(post_rms > 0.15, "attack must decode with strong energy ({post_rms})");
    assert!(
        pre_rms < post_rms * 0.005,
        "pre-echo before transient onset must be >46 dB below attack RMS (pre={pre_rms}, post={post_rms})"
    );
}

#[test]
fn all_nine_mpeg1_mpeg2_and_mpeg25_sample_rates_and_channel_modes_roundtrip_cleanly() {
    let cases = [
        (48_000_u32, 192_u16, ChannelMode::JointStereo),
        (44_100, 160, ChannelMode::Stereo),
        (32_000, 128, ChannelMode::Mono),
        (24_000, 96, ChannelMode::JointStereo),
        (22_050, 80, ChannelMode::Stereo),
        (16_000, 64, ChannelMode::Mono),
        (12_000, 48, ChannelMode::JointStereo),
        (11_025, 40, ChannelMode::Stereo),
        (8_000, 32, ChannelMode::Mono),
    ];

    for (sr, kbps, ch_mode) in cases {
        let ch = if ch_mode == ChannelMode::Mono { 1 } else { 2 };
        let frames = (sr as usize) / 2;
        let mut pcm = Vec::with_capacity(frames * ch);
        let tone_hz = ((sr as f64) * 0.08).min(700.0);
        for i in 0..frames {
            let t = (i as f64) / (sr as f64);
            let env = (t / 0.03).min(1.0) * ((0.5 - t) / 0.03).clamp(0.0, 1.0);
            let s = (env
                * (0.35 * (2.0 * PI * tone_hz * t).sin()
                    + 0.22 * (2.0 * PI * (tone_hz * 1.618_034) * t).sin()))
                as f32;
            pcm.push(s);
            if ch == 2 {
                pcm.push(s * 0.85);
            }
        }

        let mut enc = LameEncoder::new(EncoderConfig {
            sample_rate_hz: sr,
            channel_mode: ch_mode,
            rate_mode: RateMode::Cbr { kbps },
            quality: 2,
            write_xing_lame_tag: false,
        })
        .unwrap();

        let mut mp3 = Vec::new();
        enc.encode_interleaved_f32(&pcm, &mut mp3).unwrap();
        enc.flush(&mut mp3).unwrap();

        let dec = decode_mp3_bytes(mp3);
        assert_eq!(dec.decode_errors, 0, "decode error at {sr} Hz {ch_mode:?}");
        assert_eq!(dec.sample_rate_hz, sr);
        assert_eq!(dec.channels, ch);

        // MPEG-2 / MPEG-2.5 synthesis delay is also ENCDELAY + DECDELAY = 1104..1105 samples!
        let (lag, snr_db) =
            compute_best_aligned_snr_db(&pcm, &dec.interleaved, ch, (sr as usize) / 20);
        assert!(
            (1095..=1115).contains(&lag),
            "expected delay ~1105 at {sr} Hz, got {lag}"
        );
        assert!(
            snr_db >= 18.0,
            "expected >= 18 dB round-trip SNR at {sr} Hz {kbps} kbps {ch_mode:?}, got {snr_db:.2} dB"
        );
    }
}
