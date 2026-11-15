//! What a run ran on and what it cost: the processor, memory and operating system, and the
//! wall time, CPU time and peak memory of this process. `nsim run` prints these and writes
//! them to `run.txt`, so a timing quoted from one machine can be compared with another.

use std::time::Duration;

/// The machine the process runs on.
pub struct Machine {
    /// Processor name, for example "Apple M4" or "AMD Ryzen 9 7950X 16-Core Processor".
    pub cpu: String,
    /// Logical cores.
    pub cores: usize,
    /// Core types where the system reports them (Apple performance and efficiency cores).
    pub core_split: Option<(usize, usize)>,
    /// Model name where the system reports it, for example "Mac mini (Mac16,10)".
    pub model: Option<String>,
    /// Installed memory in bytes.
    pub memory: Option<u64>,
    /// Operating system and version.
    pub os: String,
}

/// Resource use of this process so far.
pub struct Usage {
    /// User plus system CPU time over all threads.
    pub cpu: Duration,
    /// Peak resident memory in bytes.
    pub peak_rss: u64,
}

impl Machine {
    pub fn detect() -> Self {
        let cores = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        let mut m = Machine { cpu: "unknown processor".into(), cores, core_split: None, model: None, memory: None, os: std::env::consts::OS.into() };
        #[cfg(target_os = "macos")]
        {
            let sysctl = |k: &str| {
                std::process::Command::new("sysctl").args(["-n", k]).output().ok().filter(|o| o.status.success()).map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
            };
            if let Some(c) = sysctl("machdep.cpu.brand_string") {
                m.cpu = c;
            }
            m.memory = sysctl("hw.memsize").and_then(|s| s.parse().ok());
            let p = sysctl("hw.perflevel0.logicalcpu").and_then(|s| s.parse().ok());
            let e = sysctl("hw.perflevel1.logicalcpu").and_then(|s| s.parse().ok());
            if let (Some(p), Some(e)) = (p, e) {
                m.core_split = Some((p, e));
            }
            let id = sysctl("hw.model");
            let name = std::process::Command::new("system_profiler")
                .arg("SPHardwareDataType")
                .output()
                .ok()
                .and_then(|o| String::from_utf8_lossy(&o.stdout).lines().find_map(|l| l.trim().strip_prefix("Model Name:").map(|s| s.trim().to_string())));
            m.model = match (name, id) {
                (Some(n), Some(i)) => Some(format!("{n} ({i})")),
                (n, i) => n.or(i),
            };
            if let Some(v) = std::process::Command::new("sw_vers").arg("-productVersion").output().ok().map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string()) {
                m.os = format!("macOS {v}");
            }
        }
        #[cfg(target_os = "linux")]
        {
            let read = |p: &str| std::fs::read_to_string(p).unwrap_or_default();
            if let Some(c) = read("/proc/cpuinfo").lines().find_map(|l| l.strip_prefix("model name").map(|s| s.trim_start_matches([' ', '\t', ':']).to_string())) {
                m.cpu = c;
            }
            m.memory = read("/proc/meminfo").lines().find_map(|l| l.strip_prefix("MemTotal:")).and_then(|s| s.trim().trim_end_matches("kB").trim().parse::<u64>().ok()).map(|k| k * 1024);
            let board = read("/sys/devices/virtual/dmi/id/product_name").trim().to_string();
            if !board.is_empty() {
                m.model = Some(board);
            }
            if let Some(name) = read("/etc/os-release").lines().find_map(|l| l.strip_prefix("PRETTY_NAME=").map(|s| s.trim_matches('"').to_string())) {
                m.os = name;
            }
        }
        #[cfg(target_os = "windows")]
        {
            if let Ok(c) = std::env::var("PROCESSOR_IDENTIFIER") {
                m.cpu = c;
            }
            m.os = "Windows".into();
        }
        m
    }

    /// One line, for example "Apple M4, Mac mini (Mac16,10), 10 cores (4 performance + 6
    /// efficiency), 16 GB RAM, macOS 27.2.1".
    pub fn describe(&self) -> String {
        let mut s = self.cpu.clone();
        if let Some(m) = &self.model {
            s += &format!(", {m}");
        }
        s += &format!(", {} cores", self.cores);
        if let Some((p, e)) = self.core_split {
            s += &format!(" ({p} performance + {e} efficiency)");
        }
        if let Some(b) = self.memory {
            s += &format!(", {:.0} GB RAM", b as f64 / (1u64 << 30) as f64);
        }
        s + &format!(", {}", self.os)
    }
}

impl Usage {
    /// CPU time and peak memory of this process so far, or `None` where the system does not
    /// report them.
    pub fn now() -> Option<Self> {
        #[cfg(unix)]
        {
            let mut r: libc::rusage = unsafe { std::mem::zeroed() };
            if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut r) } != 0 {
                return None;
            }
            let tv = |t: libc::timeval| Duration::new(t.tv_sec as u64, (t.tv_usec as u32) * 1000);
            // ru_maxrss is in bytes on macOS and in kilobytes on Linux and the BSDs.
            let unit = if cfg!(target_os = "macos") { 1 } else { 1024 };
            Some(Usage { cpu: tv(r.ru_utime) + tv(r.ru_stime), peak_rss: r.ru_maxrss as u64 * unit })
        }
        #[cfg(not(unix))]
        {
            None
        }
    }
}

/// A duration as "41m 12s" or "6h 05m".
pub fn hms(d: Duration) -> String {
    let s = d.as_secs();
    match s {
        0..=59 => format!("{:.1}s", d.as_secs_f64()),
        60..=3599 => format!("{}m {:02}s", s / 60, s % 60),
        _ => format!("{}h {:02}m", s / 3600, (s % 3600) / 60),
    }
}

/// The cost lines of a finished run: wall time, CPU time, how many cores were busy on average,
/// peak memory, and the throughput over the whole run (rendering and output included).
pub fn cost_lines(wall: Duration, cell_updates: f64, threads: usize) -> Vec<String> {
    let mut l = vec![format!("machine    {}", Machine::detect().describe())];
    let mut c = format!("cost       wall {}, {threads} threads", hms(wall));
    if let Some(u) = Usage::now() {
        c += &format!(
            ", CPU {} ({:.1} cores busy on average), peak memory {:.0} MB",
            hms(u.cpu),
            u.cpu.as_secs_f64() / wall.as_secs_f64().max(1e-9),
            u.peak_rss as f64 / 1e6
        );
    }
    c += &format!(", {:.0} MLUPS over the whole run", cell_updates / wall.as_secs_f64().max(1e-9) / 1e6);
    l.push(c);
    l
}
