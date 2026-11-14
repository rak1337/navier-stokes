//! Writers for PNG frames, animated GIF, MP4 (through ffmpeg when installed) and WAV.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, Command, Stdio};

pub type Result<T> = std::result::Result<T, String>;

pub fn save_png(path: &Path, w: usize, h: usize, rgb: &[u8]) -> Result<()> {
    image::save_buffer(path, rgb, w as u32, h as u32, image::ExtendedColorType::Rgb8)
        .map_err(|e| format!("writing {}: {e}", path.display()))
}

pub struct GifOut {
    enc: gif::Encoder<BufWriter<File>>,
    w: u16,
    h: u16,
    delay: u16,
}

impl GifOut {
    pub fn new(path: &Path, w: usize, h: usize, fps: u32) -> Result<Self> {
        if w > u16::MAX as usize || h > u16::MAX as usize {
            return Err("image too large for GIF".into());
        }
        let f = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
        let mut enc = gif::Encoder::new(f, w as u16, h as u16, &[]).map_err(|e| e.to_string())?;
        enc.set_repeat(gif::Repeat::Infinite).map_err(|e| e.to_string())?;
        Ok(GifOut { enc, w: w as u16, h: h as u16, delay: (100 / fps.max(1)).max(2) as u16 })
    }

    pub fn push(&mut self, rgb: &[u8]) -> Result<()> {
        let mut fr = gif::Frame::from_rgb_speed(self.w, self.h, rgb, 10);
        fr.delay = self.delay;
        self.enc.write_frame(&fr).map_err(|e| e.to_string())
    }
}

pub fn ffmpeg_available() -> bool {
    Command::new("ffmpeg")
        .arg("-version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .map(|s| s.success())
        .unwrap_or(false)
}

/// Streams raw RGB frames into ffmpeg (H.264, yuv420p).
pub struct VideoOut {
    child: Child,
    pub path: PathBuf,
}

impl VideoOut {
    pub fn new(path: &Path, w: usize, h: usize, fps: u32) -> Result<Self> {
        let child = Command::new("ffmpeg")
            .args(["-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s"])
            .arg(format!("{w}x{h}"))
            .args(["-r", &fps.to_string(), "-i", "-"])
            .args(["-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2", "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18"])
            .arg(path)
            .stdin(Stdio::piped())
            .spawn()
            .map_err(|e| format!("starting ffmpeg: {e}"))?;
        Ok(VideoOut { child, path: path.to_path_buf() })
    }

    pub fn push(&mut self, rgb: &[u8]) -> Result<()> {
        self.child
            .stdin
            .as_mut()
            .ok_or("ffmpeg stdin closed")?
            .write_all(rgb)
            .map_err(|e| format!("ffmpeg pipe: {e}"))
    }

    pub fn finish(mut self) -> Result<()> {
        drop(self.child.stdin.take());
        let st = self.child.wait().map_err(|e| e.to_string())?;
        if st.success() {
            Ok(())
        } else {
            Err(format!("ffmpeg exited with {st}"))
        }
    }
}

/// Mux a video and a WAV into `out` (copies the video stream, AAC audio).
pub fn mux_audio(video: &Path, wav: &Path, out: &Path) -> Result<()> {
    let st = Command::new("ffmpeg")
        .args(["-y", "-loglevel", "error", "-i"])
        .arg(video)
        .arg("-i")
        .arg(wav)
        .args(["-c:v", "copy", "-c:a", "aac", "-b:a", "192k", "-shortest"])
        .arg(out)
        .status()
        .map_err(|e| e.to_string())?;
    if st.success() {
        Ok(())
    } else {
        Err(format!("ffmpeg mux exited with {st}"))
    }
}

/// 16-bit PCM mono WAV.
pub fn write_wav(path: &Path, samples: &[f32], rate: u32) -> Result<()> {
    let mut f = BufWriter::new(File::create(path).map_err(|e| e.to_string())?);
    let data = (samples.len() * 2) as u32;
    let mut h = Vec::with_capacity(44);
    h.extend_from_slice(b"RIFF");
    h.extend_from_slice(&(36 + data).to_le_bytes());
    h.extend_from_slice(b"WAVEfmt ");
    h.extend_from_slice(&16u32.to_le_bytes());
    h.extend_from_slice(&1u16.to_le_bytes()); // PCM
    h.extend_from_slice(&1u16.to_le_bytes()); // mono
    h.extend_from_slice(&rate.to_le_bytes());
    h.extend_from_slice(&(rate * 2).to_le_bytes());
    h.extend_from_slice(&2u16.to_le_bytes());
    h.extend_from_slice(&16u16.to_le_bytes());
    h.extend_from_slice(b"data");
    h.extend_from_slice(&data.to_le_bytes());
    f.write_all(&h).map_err(|e| e.to_string())?;
    for &s in samples {
        let v = (s.clamp(-1.0, 1.0) * 32767.0) as i16;
        f.write_all(&v.to_le_bytes()).map_err(|e| e.to_string())?;
    }
    f.flush().map_err(|e| e.to_string())
}
