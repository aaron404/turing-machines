#![feature(cfg_boolean_literals)]
#![feature(random)]
#![feature(slice_as_chunks)]

use core::f32;
use image::{ImageBuffer, Luma};
use rle::print_rle;
use std::collections::HashMap;
use std::env;
use std::fmt::Display;
use std::fs::read_to_string;
use std::ops::Shl;
use std::sync::atomic::AtomicU32;
use std::sync::atomic::Ordering::Relaxed;
use std::time::Instant;

mod beaver;
mod compressed_tape;
mod rle;
mod types;

use beaver::Beaver;
use beaver::Progress;
use types::*;

struct Tape {
    left: Vec<Bin>,
    right: Vec<Bin>,
}

impl Tape {
    fn new() -> Self {
        Self {
            left: vec![0],
            right: vec![0],
        }
    }

    fn pos_to_bin_ref(&self, i: i32) -> &Bin {
        if i < 0 {
            let index = (i.abs() as usize - 1) / SIZE;
            if index > self.left.len() {
                return &0;
            }
            &self.left[index]
        } else {
            let index = i as usize;
            if index > self.right.len() {
                return &0;
            }
            &self.right[index]
        }
    }

    fn get(&self, i: i32) -> u8 {
        let s = SIZE as i32;
        let bin = if i < 0 { (i + 1) / s - 1 } else { i / s };
        let bit = i.rem_euclid(s);
        let side = if bin < 0 { &self.left } else { &self.right };

        let bin = if bin < 0 { -bin - 1 } else { bin } as usize;
        if bin >= side.len() {
            return 0;
        }
        (side[bin] >> bit) as u8 & 1
    }

    fn set(&mut self, i: i32, v: bool) {
        let s = SIZE as i32;
        let bin = if i < 0 { (i + 1) / s - 1 } else { i / s };
        let bit = i.rem_euclid(s);
        let side = if bin < 0 {
            &mut self.left
        } else {
            &mut self.right
        };

        let bin = if bin < 0 { -bin - 1 } else { bin } as usize;
        while bin >= side.len() {
            side.push(0);
        }

        if v {
            side[bin] |= 1 << bit;
        } else {
            side[bin] &= !(1 << bit);
        }
    }

    fn get_neighborhood(&self, i: i32) -> CacheBucket {
        let mut n = 0;
        let l_pos = i - CACHE_BUCKET_HALF_SIZE as i32;
        let left_span = 0;

        for j in 0..CACHE_BUCKET_SIZE {
            let index = i + j as i32 - CACHE_BUCKET_HALF_SIZE as i32;
            n |= (self.get(index) as CacheBucket) << j;
        }
        n
    }

    fn get_neighborhood2(&self, i: i32) -> CacheBucket {
        let l_bit = i - CACHE_BUCKET_HALF_SIZE as i32;
        let r_bit = i + CACHE_BUCKET_HALF_SIZE as i32 + 1;
        let l_bin = self.pos_to_bin_ref(l_bit);
        let r_bin = self.pos_to_bin_ref(r_bit);

        if l_bin == r_bin {
            return (*l_bin << (l_bit.rem_euclid(SIZE as i32))) as CacheBucket;
        }

        // combine low bits of rightmost bin with high bits of leftmost bin
        let mask = (1 << r_bit.rem_euclid(SIZE as i32)) - 1;
        let mut n = *r_bin & mask;
        n |= *l_bin & !mask;
        n as CacheBucket
    }

    fn get_strings(&self, pos: i32) -> (String, String) {
        let mut left_str = String::new();
        let mut right_str = String::new();

        let left_extent = self.left.len() * SIZE;
        let right_extent = self.right.len() * SIZE;

        for i in (-(left_extent as isize)..pos as isize).rev() {
            let bit = self.get(i as i32);
            left_str.push(if bit == 0 { '0' } else { '1' });
        }
        for i in pos as isize + 1..right_extent as isize {
            let bit = self.get(i as i32);
            right_str.push(if bit == 0 { '0' } else { '1' });
        }

        (
            left_str.trim_end_matches('0').to_string(),
            right_str.trim_end_matches('0').to_string(),
        )
    }
}

impl Display for Tape {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        for i in (0..self.left.len()).rev() {
            for j in 0..SIZE {
                write!(f, "{}", (self.left[i] >> j) & 1)?;
            }
        }
        write!(f, " ")?;
        for i in 0..self.right.len() {
            for j in 0..SIZE {
                write!(f, "{}", (self.right[i] >> j) & 1)?;
            }
        }
        Ok(())
    }
}

use rayon::prelude::*;

mod digits;
use digits::*;

fn main() {
    // for i in -32..=32i16 {
    //     // println!("{}: {}", i, i.rem_euclid(16));
    //     println!("  {}: {:016b}", i, 0b0000000100000000u16 << i)
    // }

    let args = env::args().collect::<Vec<_>>();
    let holdouts = read_to_string(args.get(1).unwrap_or(&"holdouts.txt".to_string()))
        .expect("failed to read holdouts file");
    let holdouts = holdouts
        .lines()
        .map(|line| line.to_string())
        .collect::<Vec<String>>();

    // const w: u32 = 128;
    // const h: u32 = 512;
    // for (i, holdout) in holdouts.iter().take(25).enumerate() {
    //     draw(holdout, w, h, 0, format!("out_{:03}.png", i));
    // }

    // enumerate_beavers();
    let skip = 0;
    let start = 0;
    Beaver::from_string(&holdouts[0]).save_thumbnail(256, 256, 1, "out/current.png".to_string());
    Beaver::from_string(&holdouts[0]).inspect(0, 256);
    // holdout_thumbnails(holdouts);
    // run_parallel(holdouts, max_steps);
    // run_cached(holdouts);
    // rle_test2(holdouts);
    // run_compressed(holdouts);
}

fn run_compressed(holdouts: Vec<String>) {
    println!("{}", holdouts[0]);
    let mut t = compressed_tape::Tape::from_string(&holdouts[0].to_string());
    t.print();
    t.find_rules();
    // t.step();
    // t.step();
    // t.step();
    // t.step();
}

const THUMBNAIL_BORDER: u32 = 1;
const THUMBNAIL_PAGE_W: u32 = 2560;
const THUMBNAIL_PAGE_H: u32 = 1140;

const fn thumbnail_by_size(tw: u32, th: u32) -> (u32, u32, u32, u32) {
    let nx = THUMBNAIL_PAGE_W / (tw + THUMBNAIL_BORDER);
    let ny = THUMBNAIL_PAGE_H / (th + THUMBNAIL_BORDER);
    (tw, th, nx, ny)
}

const fn thumbnail_by_count(nx: u32, ny: u32) -> (u32, u32, u32, u32) {
    let tw = THUMBNAIL_PAGE_W / nx - THUMBNAIL_BORDER * (nx - 1);
    let th = THUMBNAIL_PAGE_H / ny - THUMBNAIL_BORDER * (ny - 1);
    (tw, th, nx, ny)
}

// F 1011 >1 10000000
#[allow(unused)]
fn holdout_thumbnails(holdouts: Vec<String>) {
    // let holdouts = include_str!("/home/aaron/git/bb7/subtasks/25/in/holdouts03973.txt")
    //     .lines()
    //     .collect::<Vec<_>>();
    const OUT_DIR: &str = "out/thumbs";

    const NUM_PAGES: u32 = 10;
    let (tw, th, nx, ny) = thumbnail_by_count(10, 5);
    const SKIP: u32 = 100;
    let thumbs_per_page: u32 = nx * ny;
    println!("{}x{} grid, {}x{} thumbnails", nx, ny, tw, th);
    println!("  {} holdouts", holdouts.len());
    // clear output directory
    std::fs::remove_dir_all(OUT_DIR).ok();
    std::fs::create_dir_all(OUT_DIR).expect("Failed to create output directory");

    let digits = digits::load_digits();

    let t0 = Instant::now();
    for page in 0..NUM_PAGES {
        let mut grid = image::ImageBuffer::from_pixel(nx * tw - 1, ny * th - 1, Luma([128u8]));
        for y in 0..ny {
            for x in 0..nx {
                let i = page * thumbs_per_page + y * nx + x;
                if i >= holdouts.len() as u32 {
                    break;
                }
                let holdout = &holdouts[i as usize];
                let thumb = Beaver::from_string(holdout).thumbnail(tw, th, SKIP);

                let offset_x = (x * (tw + THUMBNAIL_BORDER)) as i64;
                let offset_y = (y * (th + THUMBNAIL_BORDER)) as i64;
                image::imageops::overlay(&mut grid, &thumb, offset_x, offset_y);

                for (k, digit) in i.to_string().chars().enumerate() {
                    let digit = digits
                        .get((digit as u8 - b'0') as usize)
                        .expect("Invalid digit");
                    image::imageops::overlay(
                        &mut grid,
                        digit,
                        1 + offset_x + k as i64 * 4 * digits::SCALE as i64,
                        1 + offset_y,
                    );
                }
            }
        }
        let index = page * thumbs_per_page;
        grid.save(format!("{OUT_DIR}/beavers_{:03}.png", index))
            .expect("Failed to save grid image");
    }

    let elapsed = t0.elapsed().as_secs_f32();
    println!(
        "Generated {} pages of thumbnails in {:.2}s",
        NUM_PAGES, elapsed
    );
    println!("  {} pages per sec", NUM_PAGES as f32 / elapsed);
    println!(
        "  {} thumbs per sec",
        (thumbs_per_page * NUM_PAGES) as f32 / elapsed
    );
}

#[allow(unused)]
fn enumerate_beavers() {
    let mut beavers = Beaver::enumerate(3);
    println!("enumerated {} beavers", beavers.len());
    let max_steps = 10;
    for (i, b) in beavers.iter_mut().enumerate() {
        // println!("{}: {}", i, b.get_rule());
        // b.thumbnail(32, 128, format!("beaver_{:03}.png", i));
        let mut count = 0;
        let mut halted = false;
        loop {
            if !b.step() {
                // println!("  halted at step {}", count);
                halted = true;
                break;
            }
            count += 1;
            if count >= max_steps {
                // println!("  did not halt after {} steps", count);
                break;
            }
        }
    }
}

#[allow(unused)]
fn draw(holdout: &str, w: u32, h: u32, skip: u64, fname: String) {
    println!("holdout: {:?}", holdout);
    let mut b = Beaver::from_string(&holdout.to_string());
    let mut img = image::GrayImage::new(w, h);
    let max_steps = 10000000u64;
    let mut count = 0u64;
    loop {
        count += 1;

        if !b.draw(&mut img) {
            break;
        }

        if !b.step() || count >= h as u64 {
            // println!("halted at step {}", count);
            break;
        }
    }
    img.save(fname).unwrap();
}

fn run_cached(holdouts: Vec<String>) {
    const MAX_STEPS: u64 = 100000000;

    let t0 = Instant::now();
    let num_halted = holdouts
        .par_iter()
        .take(10000)
        .filter(|holdout| {
            let mut b =
                Beaver::from_string(&holdout.split_ascii_whitespace().next().unwrap().to_string());
            let mut steps = 0u64;
            let mut halted = false;

            let t0 = Instant::now();
            loop {
                // match b.step_with_cache() {
                //     Progress::Halted(s) => {
                //         steps += s as u64;
                //         // println!("tape@{}: {}", steps, b.tape);
                //         halted = true;
                //         break;
                //     }
                //     Progress::DidNotHalt(s) => {
                //         steps += s as u64;
                //         // println!("tape@{}: {}", steps, b.tape);
                //         if steps > MAX_STEPS {
                //             break;
                //         }
                //     }
                // }
                if steps >= MAX_STEPS {
                    break;
                }
                if !b.step() {
                    halted = true;
                    break;
                } else {
                    steps += 1 as u64;
                }
            }

            let elapsed = t0.elapsed().as_secs_f32();
            // print!("holdout: {:?} ", holdout);
            // print!(
            //     "{: >7.2} M steps/sec ",
            //     steps as f32 / 1_000_000.0 / elapsed
            // );
            if halted {
                // println!("(halted at step {})", steps);
                true
            } else {
                // println!("(did not halt after {} steps) ", steps);
                false
            }
        })
        .count();

    println!("Total halted: {}/{}", num_halted, holdouts.len());
    println!("Elapsed time: {:.2}s", t0.elapsed().as_secs_f32());
    println!(
        "{:.2} M steps/sec",
        holdouts.len() as f32 / 1_000_000.0 / t0.elapsed().as_secs_f32()
    );
}

#[allow(unused)]
fn run_parallel(holdouts: Vec<&str>, max_steps: u64) {
    let halt_count = AtomicU32::new(0);
    let processed_count = AtomicU32::new(0);

    holdouts.par_iter().for_each(|holdout| {
        // println!("holdout: {:?}", holdout);

        let mut b = Beaver::from_string(&holdout.to_string());
        let mut step = 0;
        while b.step() {
            step += 1;
            if step >= max_steps {
                break;
            }
        }
        processed_count.fetch_add(1, Relaxed);
        if step == max_steps {
            // println!("  did not halt");
        } else {
            let h = halt_count.fetch_add(1, Relaxed) + 1;
            let p = processed_count.fetch_add(0, Relaxed);
            let percent = h as f32 / p as f32;
            println!("  [{}/{}] ({}) halted at step {}", h, p, percent, step);
        }
    });

    println!("halt count: {}", halt_count.fetch_add(0, Relaxed));
}

#[allow(unused)]
fn rle_test(holdouts: Vec<&str>) {
    const N: usize = 100000;
    let mut data = vec![0u8; N];
    for i in 0..N {
        data[i] = b'0' + (rand::random::<u8>() % 2) as u8;
    }

    let data = "B 111111110011111100111111001100110011111001111100111111001111111110011111111100111110011111100111110011111001100111110011001111100110011111001111110011111111100111111111001111111110011111111100111111111001111111110011111111100111111111001111111110011111001111110011111001111100110011111001100111110011001111100110011111001100111110011001111100110011111001100111110011001111100110011111001100111110011001111100110011111001100111110011001111100110011111001100111110011001111100110011111001111110011111111100111111111001111111110011111111100111111111001111111110011111111100111111111001111111110011111111100111111111001111111110011111111100111111111001111111110011111111100111111111001111100 >1 010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010101001010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101010010101010100101010101001010101001".as_bytes().to_vec();
    // data = "00000001000".as_bytes().to_vec();

    println!("data: {}", String::from_utf8_lossy(&data));

    let t0 = Instant::now();
    let res = rle::rle(&data);

    let elapsed = t0.elapsed().as_secs_f32();
    println!(
        "RLE: {} bits in {:.2}s. {:.2} steps/s",
        data.len(),
        elapsed,
        res.len() as f32 / elapsed
    );

    rle::print_rle(res);
}

// B 101110111011101110111011101110111011101110111011 >1 100010001000100010110000101010000101100101010001000000010110001011000010101000010101011
#[allow(unused)]
fn rle_test2(holdouts: Vec<&str>) {
    let holdout = holdouts[0];
    println!("holdout: {:?}", holdout);
    let mut b = Beaver::from_string(&holdout.to_string());
    for i in 0..10325 {
        if !b.step() {
            println!("halted at step {}", i);
            break;
        }
    }

    let (state, tape) = (b.state, b.get_tape_strings().0);
    println!("beaver: {}", b.tape);
    println!("state: {}", (state + b'A') as char);
    println!("left: {}", tape);
    let binding = tape.as_bytes().to_vec();
    let rle = rle::rle(&binding);
    print_rle(rle);
}

#[allow(unused)]
fn rle_bits_test() {
    const N: usize = 6;
    const NUM_BINS: usize = (N - 1) / SIZE + 1;

    let mut data: Vec<Bin> = vec![0; NUM_BINS];
    for i in 0..N {
        data[i / SIZE] |= (rand::random::<Bin>() % 2) << (i % SIZE);
    }

    for i in 0..NUM_BINS {
        println!("data[{}]: {:064b}", i, data[i]);
    }

    let t0 = Instant::now();
    // let res = rle::rle_bits(&data.to_vec(), N);
    let elapsed = t0.elapsed().as_secs_f32();
}

use std::random::random;
#[allow(unused)]
fn experiment() {
    // let mut b = Beaver::new("1RB1LC_1RC1RB_1RD0LE_1LA1LD_---0LA".to_string());
    // let mut b = Beaver::new("1RB1RD_1RC1RE_0LA0RC_1LB---_0LD1LE".to_string());
    // let mut b = Beaver::new("1RB0LD_1RC0RA_1RD0RF_1LE1LA_1RA1LE_0RB---".to_string()); // bb6 antihydra
    // let mut b = Beaver::new("1RB---_1LC1RA_1RD1LC_1LF1RE_1RC0RD_0LB0LF".to_string());
    // let mut b = Beaver::new("1RB0LD_0RC0RD_1RD0LA_1RE1RE_1LF1RB_1RZ1LG_1LC1LE".to_string());
    let mut b =
        Beaver::from_string(&"1RB1RG_1RC0RB_1RD0RE_1RE0LD_1LF1RA_---1LD_1LC1RG".to_string());

    // let mut img = image::GrayImage::new(256, 512);
    let mut img = image::GrayImage::new(1024, 1024);

    let max_steps = 10000000u64;
    // let max_steps = 10000000u64;
    // let mut snapshot_count = 500000;
    let mut snapshot_count = 100u64;
    let t0 = Instant::now();
    let mut count = 0u64;
    loop {
        count += 1;

        // if count == snapshot_count {
        //     if !b.draw(&mut img) {
        //         // if !b.draw_centered(&mut img) {
        //         // snapshot_count = u64::MAX;
        //         break;
        //     }
        //     // snapshot_count = ((snapshot_count * 1000) / 990).max(snapshot_count + 1);
        //     snapshot_count += 1;
        //     // snapshot_count *= 2;
        // }

        if !b.step() || count >= max_steps {
            println!("halted at step {}", count);
            break;
        }
    }
    let elapsed = t0.elapsed().as_secs_f32();

    img.save("out.png").unwrap();

    // println!("position: {}", b.position);
    println!(
        "{} steps in {:.2}s. {:.2} steps/s",
        count,
        elapsed,
        count as f32 / elapsed
    );

    // rle test
    // rle_test();

    // rle_bits_test();
}
