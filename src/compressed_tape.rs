use std::{
    collections::HashMap,
    fmt::Display,
    num::{NonZeroU8, NonZeroU16, NonZeroU32, NonZeroU64, NonZeroU128},
    random::random,
};

use crate::beaver::Transition;

const MAX_STEPS: u128 = 1000000;

// Blocks in a compressed tape can either be Zinifinity (infinite run of zeros)
// or a finite pattern of bits with a length of up to 121 bits. The maximum
// pattern length can be chosen here to adjust the performance.
// Patterns use the low bits to store the pattern length and the upper bits to
// store the pattern itself, depending on the size of the type:
//   u8   -> 3 bits length, 5 bits pattern
//   u16  -> 4 bits length, 12 bits pattern
//   u32  -> 5 bits length, 27 bits pattern
//   u64  -> 6 bits length, 58 bits pattern
//   u128 -> 7 bits length, 121 bits pattern
// enum Block {
//     Zinfinity,
//     // #[cfg(max_pattern_len = "8")]
//     // Pattern(NonZeroU8),
//     // #[cfg(max_pattern_len = "16")]
//     // Pattern(NonZeroU16),
//     // #[cfg(max_pattern_len = "32")]
//     Pattern(NonZeroU32),
//     // #[cfg(max_pattern_len = "64")]
//     // Pattern(NonZeroU64),
//     // #[cfg(max_pattern_len = "128")]
//     // Pattern(NonZeroU128),
// }
struct Block(u32, u32);

impl Block {
    const ZINF: Block = Block(0, u32::MAX);
    // const ZERO: Block = Block(1);
    const MAX_PATTERN_LEN: usize = 27;

    fn new(pattern: u32, len: u8) -> Self {
        Block((pattern << (len as u32)) | len as u32, 1)
    }

    fn get_len(&self) -> usize {
        return (self.0 as usize & 0b11111) + 1;
    }

    fn get_pattern(&self) -> u32 {
        self.0 >> 5
    }
}

enum Dir {
    Left,
    Right,
}

impl Dir {
    fn from_offset(offset: i8) -> Self {
        match offset {
            -1 => Dir::Left,
            1 => Dir::Right,
            _ => panic!(),
        }
    }
}

impl Display for Dir {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Dir::Left => write!(f, "Left"),
            Dir::Right => write!(f, "Right"),
        }
    }
}

struct CacheEntry {
    new_pattern: Block,
    num_steps: u32,
}

#[derive(Hash)]
struct CacheKey(u8, u32);

// tape stores two vectors of 'Blocks', one for each direction from the current position
// the value of the bit under the current position is stored separately.
// The end of the tape in each direction implicitly is Zinfinity
pub struct Tape {
    state: u8,
    current: bool,
    dir: Dir,
    rules: Vec<[Transition; 2]>,
    steps: u128,
    left: Vec<Block>,
    right: Vec<Block>,
    cache: HashMap<CacheKey, CacheEntry>,
}

impl Tape {
    pub fn new(rules: Vec<[Transition; 2]>) -> Self {
        let mut left = vec![];
        // for i in 0..10 {
        //     left.push(Block(random::<u32>()));
        // }
        let dir = Dir::from_offset(rules[0][0].dir());
        Tape {
            state: 0,
            rules,
            steps: 0,
            current: false,
            dir,
            left,
            right: vec![],
            cache: HashMap::new(),
        }
    }

    pub fn from_string(rule: &String) -> Self {
        println!("creating tape from string {}", rule);
        let mut rules = Vec::new();
        // let mut cache = Vec::new();
        for t in rule.split("_") {
            let (left, right) = t.split_at(3);
            rules.push([Transition::from_str(left), Transition::from_str(right)]);
            // cache.push(HashMap::new()); // one cache per state
        }

        Self::new(rules)
    }

    pub fn find_rules(&self) {
        let mut found_rules: [Vec<Block>; Block::MAX_PATTERN_LEN] = Default::default();

        for len in 1..Block::MAX_PATTERN_LEN {
            let factors = get_factors(len);
            let mut rule_count = 0;
            for start_state in 0..self.rules.len() as u8 {
                for i in 0u32..(1 << len) - 1 {
                    let pattern = i;
                    let mut state = start_state;
                    let mut tape: u32 = pattern;
                    let mut steps = 0;
                    let mut pos = 0u8;
                    let mut halted = false;
                    let mut max_pos = 0;

                    while pos < len as u8 && steps < MAX_STEPS {
                        let symbol = (tape >> pos) & 1;
                        let transition = self.rules[state as usize][symbol as usize];
                        if !transition.valid() {
                            halted = true;
                            break;
                        }

                        if transition.write() {
                            tape |= 1 << pos;
                        } else {
                            tape &= !(1 << pos);
                        }

                        state = transition.next_state();

                        max_pos = max_pos.max(pos);
                        pos = pos.wrapping_add_signed(transition.dir());
                        steps += 1;
                    }

                    if halted {
                        // println!("Halted");
                    }

                    if pos == len as u8 && state == start_state {
                        // println!("Found rule: {state}>{pattern:0len$b} -> {tape:0len$b}>{state}");

                        let mut rule_exists = false;
                        'outer: for &f in factors.iter() {
                            // println!("  factor {f}");
                            for rule in found_rules[f as usize].iter().map(|r| r.get_pattern()) {
                                let mut duplicated = 0u32;
                                for k in 0..len / f as usize {
                                    duplicated |= rule << k * f as usize;
                                    // println!(" - {duplicated:0len$b}");
                                }
                                if duplicated == pattern {
                                    rule_exists = true;
                                    println!("rule exists: {rule:len$b} {duplicated:len$b}");
                                    break 'outer;
                                }
                            }
                        }
                        if !rule_exists {
                            rule_count += 1;
                            found_rules[len].push(Block::new(pattern, len as u8));
                        }
                    }
                }
            }
            println!("found {rule_count} rules for len {len}");
        }
    }

    pub fn reset(&mut self) {
        self.dir = Dir::from_offset(self.rules[0][0].dir());
        self.steps = 0;
        self.state = 0;
        self.current = false;
        self.left = vec![];
        self.right = vec![];
        self.cache = HashMap::new();
    }

    pub fn step(&mut self) {
        println!(" dir: {}", self.dir);
        let (fwd, bwd) = match self.dir {
            Dir::Left => (&mut self.left, &mut self.right),
            Dir::Right => (&mut self.right, &mut self.left),
        };

        if fwd.len() == 0 {
            // we're at the end of the tape, create temporary tape
            let mut state = self.state;
            let mut tmp: u32 = 0;
            let mut steps = 0;
            let mut pos = 0u8;
            let mut halted = false;
            let mut max_pos = 0;

            while pos < Block::MAX_PATTERN_LEN as u8 && steps < MAX_STEPS {
                let symbol = (tmp >> pos) & 1;
                let transition = self.rules[state as usize][symbol as usize];
                if !transition.valid() {
                    halted = true;
                    break;
                }

                if transition.write() {
                    println!("  {} {} 1", pos, state);
                    tmp |= 1 << pos;
                    println!("  tmp: {tmp:b}");
                } else {
                    tmp &= !(1 << pos);
                    println!("  {} {} 0", pos, state);
                }

                state = transition.next_state();

                max_pos = max_pos.max(pos);
                pos = pos.wrapping_add_signed(transition.dir());
                steps += 1;
            }

            println!("{:b}", tmp);
            print!("exited tmp block after {steps} steps ");
            if pos == u8::MAX {
                print!("to the left");
                self.dir = Dir::Left;
            } else {
                print!("to the right");
                self.dir = Dir::Right;
            }

            if halted {
                println!(" (halted)");
            } else {
                println!(" (did not halt)");
            }

            println!("pattern len: {}", max_pos);

            self.state = state;
            self.steps += steps;
            // fwd.push()
            let block = Block::new(tmp, max_pos);
            println!("Adding new cache entry:");
            println!(
                "  pattern: {:0len$b}",
                block.get_pattern(),
                len = block.get_len()
            );
            println!("  -> {:032b}", block.0);
            fwd.push(block);
        } else {
            println!("asdf");
        }
    }

    pub fn print(&self) {
        print!("0∞ ");
        for block in self.left.iter().rev() {
            let len = block.get_len();
            let pattern = block.get_pattern() & ((1 << len) - 1);
            print!("{:0len$b}", pattern);
            print!("{} ", superscript(len));
        }
        match self.dir {
            Dir::Left => print!("<{} ", self.current as u8),
            Dir::Right => print!("{}> ", self.current as u8),
        }

        for block in self.right.iter() {
            let len = block.get_len();
            let pattern = block.get_pattern();
            print!("{:0len$b}", pattern);
        }
        println!("0∞");
    }
}

pub fn print_rle(rle: Vec<(usize, &[u8])>) {
    print!("0∞ ");

    for (count, chunk) in rle {
        let chunk_str = String::from_utf8_lossy(chunk);
        print!("{chunk_str}{} ", superscript(count));
    }

    println!("0∞");
}

fn superscript(n: usize) -> String {
    let mut result = String::new();
    for c in n.to_string().chars() {
        let c = match c {
            '0' => '⁰',
            '1' => '¹',
            '2' => '²',
            '3' => '³',
            '4' => '⁴',
            '5' => '⁵',
            '6' => '⁶',
            '7' => '⁷',
            '8' => '⁸',
            '9' => '⁹',
            _ => c,
        };
        result.push(c);
    }
    result
}

fn get_factors(n: usize) -> Vec<u8> {
    let mut factors = Vec::new();
    let mut i = 2;

    while i <= n / 2 {
        if n % i == 0 {
            factors.push(i as u8);
        }
        i += 1;
    }

    factors
}
