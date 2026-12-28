//! What `-j` may change, and what it may not. One thread reads, compares and
//! writes, the others only compress. So the reads are the same at every `-j`,
//! and a run never has more threads than it was given.

use flate2::bufread::GzDecoder;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::Path;
use std::process::{Command, Stdio};

/// Reads of 150 bases that compress like real ones. One in five is a copy of
/// an earlier one under another name.
fn reads(count: usize, mate: usize, fastq: bool) -> String {
    let mut text = String::new();
    for i in 0..count {
        let origin = if i % 5 == 4 { i / 10 * 5 } else { i };
        let mut state = (origin * 2 + mate) as u64;
        let mut line = |letters: &[u8; 4]| -> String {
            let mut draw = || {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                letters[(state >> 62) as usize] as char
            };
            (0..150).map(|_| draw()).collect()
        };
        let bases = line(b"ACGT");
        if fastq {
            let quality = line(b",:FF");
            text += &format!("@read{i}/{mate}\n{bases}\n+\n{quality}\n");
        } else {
            text += &format!(">read{i}/{mate}\n{bases}\n");
        }
    }
    text
}

/// FastDedup in the folder `dir`, with the options as one types them.
fn fastdedup(dir: &Path, options: &str) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_fastdedup"));
    command.current_dir(dir).env_remove("FASTSUITE_THREADS");
    command.arg("--force").args(options.split(' '));
    command
}

/// Runs it, and returns what it wrote to stdout.
fn run(dir: &Path, options: &str) -> Vec<u8> {
    let output = fastdedup(dir, options).output().unwrap();
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{options}: {error}");
    output.stdout
}

/// Reads one gzip member, and refuses anything behind it: some readers stop
/// after the first member and would lose the rest without a word.
fn gunzip(packed: &[u8]) -> Vec<u8> {
    let mut decoder = GzDecoder::new(packed);
    let mut text = Vec::new();
    decoder.read_to_end(&mut text).unwrap();
    assert!(decoder.into_inner().is_empty(), "more than one gzip member");
    text
}

#[test]
fn the_reads_do_not_depend_on_the_threads() {
    let dir = assert_fs::TempDir::new().unwrap();
    let cores = std::thread::available_parallelism().unwrap().get();
    let both = |end: &str| [1, 2].map(|m| fs::read(dir.join(format!("o{m}.{end}"))).unwrap());
    for (end, format, lines) in [("fq", "fastq", 4), ("fa", "fasta", 2)] {
        for mate in [1, 2] {
            let text = reads(6000, mate, format == "fastq");
            fs::write(dir.join(format!("r{mate}.{end}")), text).unwrap();
        }
        let pair = format!("-1 r1.{end} -2 r2.{end}");
        run(&dir, &format!("{pair} -o o1.{end} -p o2.{end} -j 1"));
        let expected = both(end);
        let kept = expected[0].iter().filter(|&&b| b == b'\n').count() / lines;
        assert_eq!(kept, 4800, "one read in five is a copy");

        for level in [1, 6] {
            let mut files = Vec::new();
            for threads in [2, 3, 8, 0] {
                let how = format!("-c {level} -j {threads}");
                run(&dir, &format!("{pair} -o o1.{end} -p o2.{end} {how}"));
                assert!(both(end) == expected, "{end} {how}");

                run(&dir, &format!("{pair} -o o1.{end}.gz -p o2.{end}.gz {how}"));
                let packed = both(&format!("{end}.gz"));
                assert!(
                    packed.each_ref().map(|p| gunzip(p)) == expected,
                    "{end}.gz {how}"
                );
                // On a single core `-j 0` is `-j 1`, which compresses in one piece.
                if threads > 0 || cores > 1 {
                    files.push(packed);
                }

                let stream = format!("-o - --out-format {format} --out-compression gz");
                let packed = run(&dir, &format!("-1 r1.{end} {stream} {how}"));
                assert!(gunzip(&packed) == expected[0], "{stream} {how}");
            }
            let same = files.iter().all(|f| *f == files[0]);
            assert!(same, "{end}.gz -c {level}: the file depends on the threads");
        }
    }
}

/// The highest number of threads of a run on four, while its input is open.
#[cfg(target_os = "linux")]
fn threads_of_a_run(dir: &Path, output: &str, wanted: usize) -> usize {
    let mut command = fastdedup(dir, &format!("-1 - -o {output} -j 4 -q"));
    let mut child = command.stdin(Stdio::piped()).spawn().unwrap();
    let status = format!("/proc/{}/status", child.id());
    let count = || -> usize {
        let text = fs::read_to_string(&status).unwrap();
        let line = text.lines().find_map(|l| l.strip_prefix("Threads:"));
        line.unwrap().trim().parse().unwrap()
    };
    let mut highest = 0;
    for piece in reads(6000, 1, true).as_bytes().chunks(1 << 16) {
        child.stdin.as_mut().unwrap().write_all(piece).unwrap();
        highest = highest.max(count());
    }
    // The last pieces may still be in the pipe.
    for _ in 0..200 {
        highest = highest.max(count());
        if highest >= wanted {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    drop(child.stdin.take());
    assert!(child.wait().unwrap().success());
    highest
}

#[test]
#[cfg(target_os = "linux")]
fn a_run_never_has_more_threads_than_it_was_given() {
    let dir = assert_fs::TempDir::new().unwrap();
    assert_eq!(threads_of_a_run(&dir, "o.fq", 1), 1, "plain output");
    assert_eq!(threads_of_a_run(&dir, "o.fq.gz", 4), 4, "gzip output");
}

/// `/dev/full` is a disk without room. With a few reads that only shows when
/// the output is closed, with many reads already on the way.
#[test]
#[cfg(target_os = "linux")]
fn a_full_disk_is_an_error_at_every_thread_count() {
    let dir = assert_fs::TempDir::new().unwrap();
    for name in ["full.fq", "full.fq.gz"] {
        std::os::unix::fs::symlink("/dev/full", dir.join(name)).unwrap();
    }
    for count in [5, 40_000] {
        for mate in [1, 2] {
            fs::write(dir.join(format!("r{mate}.fq")), reads(count, mate, true)).unwrap();
        }
        for outputs in [
            "-o full.fq",
            "-o full.fq.gz",
            "-2 r2.fq -o o1.fq -p full.fq",
            "-2 r2.fq -o o1.fq.gz -p full.fq.gz",
            "-o -",
            "-o - --out-compression gz",
        ] {
            for threads in [1, 4] {
                let options = format!("-1 r1.fq {outputs} -j {threads}");
                let stdout = File::options().write(true).open("/dev/full").unwrap();
                let run = fastdedup(&dir, &options).stdout(stdout).output().unwrap();
                let error = String::from_utf8_lossy(&run.stderr);
                assert_eq!(
                    run.status.code(),
                    Some(1),
                    "{count} reads, {options}: {error}"
                );
                assert!(
                    error.contains("No space left on device"),
                    "{options}: {error}"
                );
            }
        }
    }
}

/// A run that stops at a missing mate leaves the pairs before it, in files
/// that can be read, at every `-j`.
#[test]
fn a_refused_run_leaves_the_same_reads_behind() {
    let dir = assert_fs::TempDir::new().unwrap();
    fs::write(dir.join("r1.fq"), reads(6000, 1, true)).unwrap();
    fs::write(dir.join("r2.fq"), reads(5999, 2, true)).unwrap();
    let left = |threads: usize| {
        let options = format!("-1 r1.fq -2 r2.fq -o o1.fq.gz -p o2.fq.gz -j {threads}");
        let run = fastdedup(&dir, &options).output().unwrap();
        assert_eq!(run.status.code(), Some(1));
        ["o1.fq.gz", "o2.fq.gz"].map(|name| gunzip(&fs::read(dir.join(name)).unwrap()))
    };
    let expected = left(1);
    assert!(expected[0].len() > 1 << 20);
    assert!(left(4) == expected);
}
