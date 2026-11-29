//! Criterion benchmarks of the building blocks and of a full gate bootstrap.
//! Run with `cargo bench` (pin to one core: `taskset -c 0 cargo bench`).

use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};
use final_rs::fft::Fft;
use final_rs::ngs::{ExtProdScratch, NgsSecretKey, encrypt_vector, external_product};
use final_rs::params::{BaseKind, N, Q_BOOT};
use final_rs::sampler::{UniformTernary, seeded_rng, uniform_mod};
use final_rs::{KeyConfig, SchemeLwe, SchemeNtru};

fn external_products(c: &mut Criterion) {
    let fft = Fft::new();
    let mut rng = seeded_rng(1);
    let sk = NgsSecretKey::generate(&UniformTernary, &mut rng, Q_BOOT);
    let acc: Vec<i32> = (0..N).map(|_| uniform_mod(&mut rng, Q_BOOT) as i32).collect();
    let mut scratch = ExtProdScratch::new();
    let mut out = vec![0i32; N];
    for (base, log_b, len) in [(8i64, 3u32, 7usize), (16, 4, 5)] {
        let ct = encrypt_vector(1, base, len, &sk, &UniformTernary, &mut rng, &fft);
        c.bench_function(&format!("external product B={base} l={len}"), |b| {
            b.iter(|| external_product(&mut out, black_box(&acc), &ct, log_b, Q_BOOT, &fft, &mut scratch))
        });
    }
}

fn gates(c: &mut Criterion) {
    let mut g = c.benchmark_group("NAND + bootstrap");
    g.sample_size(30);
    let lwe = SchemeLwe::new(&KeyConfig::upstream(BaseKind::Lwe), seeded_rng(2));
    let (x, y) = (lwe.encrypt(1), lwe.encrypt(0));
    g.bench_function("LWE", |b| b.iter(|| lwe.nand(black_box(&x), black_box(&y))));
    drop(lwe);
    let ntru = SchemeNtru::new(&KeyConfig::upstream(BaseKind::Ntru), seeded_rng(3));
    let (x, y) = (ntru.encrypt(1), ntru.encrypt(0));
    g.bench_function("MNTRU", |b| b.iter(|| ntru.nand(black_box(&x), black_box(&y))));
    g.finish();
}

criterion_group!(benches, external_products, gates);
criterion_main!(benches);
