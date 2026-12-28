//! Gzip on several threads.
//!
//! The output is cut into blocks that are compressed apart. Each block knows
//! the 32 KiB before it, which is as far back as deflate can look, so the file
//! is hardly larger than one compressed in a single piece. The result is one
//! ordinary gzip member, and its bytes do not depend on the number of threads.

use crate::writer::Output;
use crossbeam_channel::{Receiver, Sender, bounded, unbounded};
use flate2::{Compress, Compression, Crc, FlushCompress};
use std::cell::Cell;
use std::collections::VecDeque;
use std::io::{self, Write};
use std::rc::Rc;

const BLOCK: usize = 256 << 10;
const WINDOW: usize = 32 << 10;

/// A block to compress. Its first `known` bytes are the end of the one before.
struct Job {
    bytes: Vec<u8>,
    known: usize,
    level: Compression,
    last: bool,
    done: Sender<io::Result<Packed>>,
}

/// A compressed block, and the checksum of what is in it.
struct Packed {
    bytes: Vec<u8>,
    sum: Crc,
}

impl Job {
    fn run(self) {
        // Nobody waits for the answer any more when the run has already failed.
        let _ = self.done.send(self.pack());
    }

    fn pack(&self) -> io::Result<Packed> {
        let (known, new) = self.bytes.split_at(self.known);
        let mut sum = Crc::new();
        sum.update(new);

        let mut deflate = Compress::new(self.level, false);
        if !known.is_empty() {
            deflate.set_dictionary(known)?;
        }
        let flush = if self.last {
            FlushCompress::Finish
        } else {
            FlushCompress::Sync
        };
        let mut bytes = Vec::with_capacity(new.len() / 2 + 64);
        loop {
            let taken = deflate.total_in() as usize;
            deflate.compress_vec(&new[taken..], &mut bytes, flush)?;
            // Room left means that deflate had nothing more to write.
            if bytes.len() < bytes.capacity() {
                return Ok(Packed { bytes, sum });
            }
            bytes.reserve(bytes.len());
        }
    }
}

/// The threads that help to compress. The two outputs of a pair share them.
pub struct Pool {
    /// What `-j` allows, including the thread that does everything else.
    pub threads: usize,
    running: Cell<usize>,
    jobs: Sender<Job>,
    queue: Receiver<Job>,
}

impl Pool {
    pub fn new(threads: usize) -> Rc<Self> {
        let (jobs, queue) = unbounded();
        Rc::new(Self {
            threads,
            running: Cell::new(1),
            jobs,
            queue,
        })
    }

    /// Queues a block. Each of the first blocks starts a thread, so a plain
    /// output starts none.
    fn send(&self, job: Job) {
        if self.running.get() < self.threads {
            self.running.set(self.running.get() + 1);
            let queue = self.queue.clone();
            std::thread::spawn(move || queue.iter().for_each(Job::run));
        }
        self.jobs
            .send(job)
            .expect("the pool holds the other end of its queue");
    }
}

/// A gzip file whose blocks are compressed by a [`Pool`].
pub struct ParGzEncoder<W: Write> {
    out: W,
    pool: Rc<Pool>,
    level: Compression,
    bytes: Vec<u8>,
    known: usize,
    /// The blocks that are not written yet, the oldest first.
    waiting: VecDeque<Receiver<io::Result<Packed>>>,
    sum: Crc,
    closed: bool,
}

impl<W: Write> ParGzEncoder<W> {
    pub fn new(mut out: W, level: Compression, pool: Rc<Pool>) -> io::Result<Self> {
        // Deflate, no name, no date, unknown system.
        out.write_all(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255])?;
        Ok(Self {
            out,
            pool,
            level,
            bytes: Vec::with_capacity(BLOCK),
            known: 0,
            waiting: VecDeque::new(),
            sum: Crc::new(),
            closed: false,
        })
    }

    /// Hands the block over and keeps its end for the next one.
    fn ship(&mut self, last: bool) -> io::Result<()> {
        let mut next = Vec::with_capacity(WINDOW + BLOCK);
        next.extend_from_slice(&self.bytes[self.bytes.len().saturating_sub(WINDOW)..]);
        let known = std::mem::replace(&mut self.known, next.len());
        let bytes = std::mem::replace(&mut self.bytes, next);
        let (done, packed) = bounded(1);
        self.pool.send(Job {
            bytes,
            known,
            level: self.level,
            last,
            done,
        });
        self.waiting.push_back(packed);
        // Two blocks per thread keep them all busy, and bound the memory.
        while self.waiting.len() > 2 * self.pool.threads {
            self.write_oldest()?;
        }
        Ok(())
    }

    /// Writes the oldest block, and helps to compress until it is ready.
    fn write_oldest(&mut self) -> io::Result<()> {
        let Some(oldest) = self.waiting.pop_front() else {
            return Ok(());
        };
        let packed = loop {
            if let Ok(packed) = oldest.try_recv() {
                break packed;
            }
            match self.pool.queue.try_recv() {
                Ok(job) => job.run(),
                // No block is left to start, so another thread is on this one.
                Err(_) => break oldest.recv().map_err(io::Error::other)?,
            }
        }?;
        self.sum.combine(&packed.sum);
        self.out.write_all(&packed.bytes)
    }

    fn close(&mut self) -> io::Result<()> {
        self.closed = true;
        self.ship(true)?;
        while !self.waiting.is_empty() {
            self.write_oldest()?;
        }
        self.out.write_all(&self.sum.sum().to_le_bytes())?;
        self.out.write_all(&self.sum.amount().to_le_bytes())?;
        self.out.flush()
    }
}

impl<W: Write> Write for ParGzEncoder<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let room = self.known + BLOCK - self.bytes.len();
        let taken = buf.len().min(room);
        self.bytes.extend_from_slice(&buf[..taken]);
        if taken == room {
            self.ship(false)?;
        }
        Ok(taken)
    }

    fn flush(&mut self) -> io::Result<()> {
        if self.bytes.len() > self.known {
            self.ship(false)?;
        }
        while !self.waiting.is_empty() {
            self.write_oldest()?;
        }
        self.out.flush()
    }
}

impl<W: Write> Output for ParGzEncoder<W> {
    fn finish(mut self: Box<Self>) -> io::Result<()> {
        self.close()
    }
}

/// Like `GzEncoder`: a run that stops early leaves a file that can be read.
impl<W: Write> Drop for ParGzEncoder<W> {
    fn drop(&mut self) {
        if !self.closed {
            let _ = self.close();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::bufread::GzDecoder;
    use flate2::write::GzEncoder;
    use std::io::Read;

    /// Bytes that cannot be compressed.
    fn noise(len: usize) -> Vec<u8> {
        let mut state = 1u64;
        let mut draw = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 56) as u8
        };
        (0..len).map(|_| draw()).collect()
    }

    /// Writes in pieces of an odd size, so that they never end with a block.
    fn pack(text: &[u8], level: u32, threads: usize) -> Vec<u8> {
        let mut packed = Vec::new();
        let mut encoder =
            ParGzEncoder::new(&mut packed, Compression::new(level), Pool::new(threads)).unwrap();
        for piece in text.chunks(70_001) {
            encoder.write_all(piece).unwrap();
            assert!(encoder.waiting.len() <= 2 * threads, "too much memory");
        }
        Box::new(encoder).finish().unwrap();
        packed
    }

    /// The decoder also checks the checksum and the length at the end.
    fn unpack(packed: &[u8]) -> Vec<u8> {
        let mut decoder = GzDecoder::new(packed);
        let mut text = Vec::new();
        decoder.read_to_end(&mut text).unwrap();
        assert!(decoder.into_inner().is_empty(), "more than one gzip member");
        text
    }

    #[test]
    fn every_length_comes_back() {
        let noise = noise(9 * BLOCK);
        let letters: Vec<u8> = noise.iter().map(|b| b"ACGT"[*b as usize % 4]).collect();
        let lengths = [0, 1, WINDOW, BLOCK - 1, BLOCK, BLOCK + 1, 9 * BLOCK - 5];
        for text in [&noise, &letters] {
            for (len, level) in lengths.iter().flat_map(|&len| [1, 6, 9].map(|l| (len, l))) {
                let packed = pack(&text[..len], level, 2);
                assert!(unpack(&packed) == text[..len], "{len} bytes, level {level}");
                // A single thread has to compress every block itself.
                for threads in [1, 7] {
                    let same = pack(&text[..len], level, threads) == packed;
                    assert!(same, "{len} bytes, level {level}, {threads} threads");
                }
            }
        }
    }

    /// The same 20,000 bytes over and over: a block that did not know the one
    /// before would have to store them again.
    #[test]
    fn a_block_knows_the_one_before() {
        let text = noise(20_000).repeat(100);
        let mut single = GzEncoder::new(Vec::new(), Compression::new(6));
        single.write_all(&text).unwrap();
        let single = single.finish().unwrap().len();
        let blocks = pack(&text, 6, 4).len();
        assert!(
            blocks < single + 1000,
            "{blocks} bytes in blocks, {single} in one piece"
        );
    }

    /// A disk that is full for a moment: the write with this number fails.
    struct FullOnce(usize);

    impl Write for FullOnce {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.flush()?;
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            self.0 = self.0.wrapping_sub(1);
            if self.0 == 0 {
                Err(io::ErrorKind::StorageFull.into())
            } else {
                Ok(())
            }
        }
    }

    #[test]
    fn no_error_is_lost() {
        let text = noise(20 * BLOCK);
        // The head, 21 blocks, two numbers at the end, and the last flush.
        for failing in 1..=26 {
            let encoder = ParGzEncoder::new(FullOnce(failing), Compression::new(1), Pool::new(2));
            let result = encoder.and_then(|mut encoder| {
                encoder.write_all(&text)?;
                Box::new(encoder).finish()
            });
            assert_eq!(result.is_err(), failing <= 25, "write {failing}");
        }
    }

    #[test]
    fn a_flush_writes_everything_so_far() {
        let mut packed = Vec::new();
        let mut encoder =
            ParGzEncoder::new(&mut packed, Compression::new(6), Pool::new(3)).unwrap();
        encoder.write_all(b"before").unwrap();
        encoder.flush().unwrap();
        let mut start = [0; 6];
        GzDecoder::new(&encoder.out[..])
            .read_exact(&mut start)
            .unwrap();
        assert_eq!(&start, b"before");
        encoder.write_all(b" and after").unwrap();
        drop(encoder);
        assert_eq!(unpack(&packed), b"before and after");
    }
}
