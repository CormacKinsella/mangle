//! Which combinations of variants become output sequences.

use crate::plan::Plan;
use crate::spec::Freq;
use clap::ValueEnum;
use rand::seq::SliceRandom;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;

/// Products written by `mix` when `--products` is not given.
pub const DEFAULT_PRODUCTS: usize = 10;
/// Most products `mix` may make. Fixed value; the output size limit is the real brake.
pub const MAX_PRODUCTS: usize = 100;

/// Settings for `mix` mode.
#[derive(Clone, Copy, Debug)]
pub struct MixParams {
    /// Products to make, not counting the unmodified input.
    pub products: usize,
    /// Frequency for variants whose `freq` cell is blank (`Unset` = skewed random draw).
    pub freq: Freq,
    pub seed: u64,
}

impl Default for MixParams {
    fn default() -> Self {
        MixParams { products: DEFAULT_PRODUCTS, freq: Freq::Unset, seed: 42 }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, ValueEnum)]
pub enum Mode {
    /// A population with freely mixing variants, e.g. recombining organisms. Makes `--products` outputs, with each variant carried by a fraction of them (its `freq`). A nested variant must travel with its parent. Linkage disequilibrium is not (yet) accounted for.
    Mix,
    /// One lineage gaining changes over time, e.g. serial passage or tumour progression: unmodified input, v1, v1+v2, v1+v2+v3, ... (spec order; parents always precede children).
    Ladder,
    /// Independent lineages from one ancestor, e.g. a clonal outbreak: each variant on its own (plus its ancestors, since a nested variant needs its parent).
    Star,
}

#[derive(Clone, Debug)]
pub struct OutSet {
    pub name: String,
    pub active: Vec<bool>,
}

/// `product_0000` is the unmodified input; the rest are `product_0001`, `product_0002`, ... in output order.
/// Which variants each product holds is recorded in `products.tsv`.
fn product_name(rank: usize, width: usize) -> String {
    format!("product_{rank:0width$}")
}

/// Which variants each of `mix.products` products carries. A top-level variant goes to `round(freq x products)`
/// products, a nested one to `round(freq x parent's carriers)` of the products that carry its parent (so it never
/// travels without it). At least 1 either way, so every variant appears somewhere; chosen at random. Products may end up with no variants (reported in the log).
/// Uses its own random stream, so the plan is unaffected.
fn mix_sets(plan: &Plan, mix: &MixParams) -> Vec<Vec<bool>> {
    let (n, p) = (plan.nodes.len(), mix.products);
    let mut rng = ChaCha8Rng::seed_from_u64(mix.seed);
    rng.set_stream(1);
    let mut sets = vec![vec![false; n]; p];
    // products carrying each variant (parents precede children, so a parent's list is ready first)
    let mut carriers: Vec<Vec<usize>> = Vec::with_capacity(n);
    for node in &plan.nodes {
        let f = if node.freq == Freq::Unset { mix.freq } else { node.freq }.draw(&mut rng);
        let mut pool: Vec<usize> = node.parent.map_or_else(|| (0..p).collect(), |q| carriers[q].clone());
        let k = ((f * pool.len() as f64).round() as usize).clamp(1, pool.len());
        pool.shuffle(&mut rng);
        pool.truncate(k);
        pool.sort_unstable();
        carriers.push(pool);
    }
    for (i, c) in carriers.iter().enumerate() {
        for &prod in c {
            sets[prod][i] = true;
        }
    }
    sets
}

pub fn build_sets(plan: &Plan, mode: Mode, drop_original: bool, mix: &MixParams) -> Vec<OutSet> {
    let n = plan.nodes.len();
    let mut sets: Vec<Vec<bool>> = Vec::new();
    if !drop_original {
        sets.push(vec![false; n]);
    }
    match mode {
        Mode::Ladder => {
            for k in 1..=n {
                let mut a = vec![false; n];
                a[..k].iter_mut().for_each(|x| *x = true);
                sets.push(a);
            }
        }
        Mode::Mix => sets.extend(mix_sets(plan, mix)),
        Mode::Star => {
            for i in 0..n {
                let mut a = vec![false; n];
                for j in plan.with_ancestors(i) {
                    a[j] = true;
                }
                sets.push(a);
            }
        }
    }
    // Padding fits the total including `product_0000`, whether or not it is written (`--drop_input`), so the same
    // spec gives the same file names either way and a rerun overwrites instead of leaving duplicates. Min 4 digits.
    // Ranks follow output order: `product_0000` is the unmodified input, so with `--drop_input` the first product is 1.
    // Every other set gets its own number, including a mix product that carries no variants.
    let offset = usize::from(drop_original);
    let width = (sets.len() + offset).to_string().len().max(4);
    sets.into_iter().enumerate().map(|(i, active)| OutSet { name: product_name(i + offset, width), active }).collect()
}
