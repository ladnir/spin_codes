use hypercat::{
    B8, B128, Error, Field, Transcript,
    brakedown::{
        Brakedown, LinearCode,
        packed::{natural::NaturalSpinPcs, spin_layout::HashLayout},
    },
    spin::SpinCode,
};
use std::{
    ffi::c_void,
    ptr::NonNull,
    time::{Duration, Instant},
};

#[link(name = "gf37", kind = "static")]
unsafe extern "C" {
    fn gf37_basis_ns() -> u64;
    fn gf37_new(k: usize, seed: u32) -> *mut c_void;
    fn gf37_work(p: *const c_void) -> *mut c_void;
    fn gf37_delete(p: *mut c_void);
    fn gf37_free(p: *mut c_void);
    fn gf37_encode(
        p: *const c_void,
        w: *mut c_void,
        to: *const u64,
        from: *const u64,
        x: *const B128,
        y: *mut B128,
        storage: bool,
    ) -> i32;
    fn gf37_basis(m: *const u64, x: *const B128, y: *mut B128, n: usize);
}

struct Gf37 {
    k: usize,
    plan: NonNull<c_void>,
    id: [u8; 32],
    to: [u64; 256],
    from: [u64; 256],
}
struct Work(NonNull<c_void>);
// SAFETY: the published plan and tables are immutable. Each call exclusively
// borrows its own independent native workspace. No thread-local ownership.
unsafe impl Send for Gf37 {}
unsafe impl Sync for Gf37 {}
unsafe impl Send for Work {}
impl Drop for Gf37 {
    fn drop(&mut self) {
        unsafe { gf37_delete(self.plan.as_ptr()) }
    }
}
impl Drop for Work {
    fn drop(&mut self) {
        unsafe { gf37_free(self.0.as_ptr()) }
    }
}

// Each column is the image of a coordinate bit. Convert into the 16x16
// GFNI matrices with reversed row byte order required by GF2P8AFFINEQB.
fn matrices(cols: &[u128; 128]) -> [u64; 256] {
    std::array::from_fn(|ij| {
        let mut m = 0;
        for b in 0..8 {
            let y = (cols[(ij % 16) * 8 + b] >> ((ij / 16) * 8)) as u8;
            for a in 0..8 {
                m |= (((y >> a) & 1) as u64) << ((7 - a) * 8 + b);
            }
        }
        m
    })
}
impl Gf37 {
    fn new(k: usize, seed: u32) -> Self {
        let basis: [u128; 128] = std::array::from_fn(|i| {
            let mut v = B128::from(B8::new(1 << (i % 8)));
            for _ in 0..i / 8 {
                v = v.mul_x();
            }
            v.as_u128()
        });
        let mut a = basis;
        let mut inv: [u128; 128] = std::array::from_fn(|i| 1 << i);
        for i in 0..128 {
            let j = (i..128).find(|&j| a[j] >> i & 1 != 0).unwrap();
            a.swap(i, j);
            inv.swap(i, j);
            for j in 0..128 {
                if j != i && a[j] >> i & 1 != 0 {
                    a[j] ^= a[i];
                    inv[j] ^= inv[i];
                }
            }
        }
        let to = matrices(&inv);
        let from = matrices(&basis);
        let mut x = [B128::ZERO; 128];
        let mut back = x;
        let unit: [B128; 128] = std::array::from_fn(|i| B128::new(1 << i));
        // SAFETY: two full 64-record tiles per call, disjoint storage.
        unsafe {
            gf37_basis(from.as_ptr(), unit.as_ptr(), x.as_mut_ptr(), 128);
            gf37_basis(to.as_ptr(), x.as_ptr(), back.as_mut_ptr(), 128);
        }
        assert_eq!(x, basis.map(B128::new));
        assert_eq!(back, unit);
        let mut h = blake3::Hasher::new();
        h.update(b"pcs37-fixture-f0656bf4-gcc15-g4-toeplitz-h4-independent-striped-native-v1");
        h.update(&seed.to_le_bytes());
        h.update(&(k as u64).to_le_bytes());
        for m in from {
            h.update(&m.to_le_bytes());
        }
        let plan = NonNull::new(unsafe { gf37_new(k, seed) }).expect("dense reference");
        Self {
            k,
            plan,
            id: *h.finalize().as_bytes(),
            to,
            from,
        }
    }
    fn apply(&self, x: &[B128], y: &mut [B128], w: &mut Work, storage: bool) -> Result<(), Error> {
        if x.len() != self.k || y.len() != 2 * self.k {
            return Err(Error::InvalidParameter);
        }
        // SAFETY: native side checks workspace dimension and streaming alignment.
        let rc = unsafe {
            gf37_encode(
                self.plan.as_ptr(),
                w.0.as_ptr(),
                self.to.as_ptr(),
                self.from.as_ptr(),
                x.as_ptr(),
                y.as_mut_ptr(),
                storage,
            )
        };
        if rc == 0 {
            Ok(())
        } else {
            Err(Error::InvalidParameter)
        }
    }
}
impl LinearCode for Gf37 {
    type Workspace = Work;
    fn dimension(&self) -> usize {
        self.k
    }
    fn length(&self) -> usize {
        2 * self.k
    }
    fn identifier(&self) -> [u8; 32] {
        self.id
    }
    fn workspace(&self) -> Result<Work, Error> {
        NonNull::new(unsafe { gf37_work(self.plan.as_ptr()) })
            .map(Work)
            .ok_or(Error::InvalidParameter)
    }
    fn encode(&self, x: &[B128], y: &mut [B128], w: &mut Work) -> Result<(), Error> {
        self.apply(x, y, w, false)
    }
    fn encode_storage(&self, x: &[B128], y: &mut [B128], w: &mut Work) -> Result<(), Error> {
        self.apply(x, y, w, true)
    }
    fn column_dot(&self, a: &[B128], b: &[B128]) -> B128 {
        assert_eq!(a.len(), b.len());
        let mut dot = B128::ZERO;
        let mut tile = [B128::ZERO; 64];
        for (coeff, col) in a.chunks(64).zip(b.chunks(64)) {
            tile[..col.len()].copy_from_slice(col);
            // SAFETY: transform reads all 64 inputs before writing the same tile.
            unsafe {
                gf37_basis(self.from.as_ptr(), tile.as_ptr(), tile.as_mut_ptr(), 64);
            }
            for (&v, &c) in tile.iter().zip(coeff) {
                dot += v * c;
            }
        }
        dot
    }
}

fn fill(x: &mut [B128]) {
    let mut state = 0x3456abcd9876u64;
    for v in x {
        let mut next = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state as u128
        };
        *v = B128::new(next() | next() << 64);
    }
}
fn field_value(x: &[B128], z: &[B128]) -> B128 {
    let mut a = x.to_vec();
    let mut len = a.len();
    for &r in z.iter().rev() {
        len /= 2;
        for i in 0..len {
            a[i] = a[i] + r * (a[i + len] + a[i]);
        }
    }
    assert_eq!(len, 1);
    a[0]
}
fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1000.
}
macro_rules! trials {
    ($pcs:ident,$x:ident,$work:ident,$kind:expr,$k:expr,$q:expr,$count:expr,$pass:expr,
     $eval:expr,$commit:expr) => {{
        let mut state = $pcs.commitment_state();
        let mut verifier = $pcs.verifier_workspace()?;
        let mut proof = $pcs.opening();
        let mut wire = Vec::new();
        let mut rng = Transcript::new(b"pcs37-evaluation-v1");
        let z: Vec<B128> = (0..$pcs.variables())
            .map(|_| rng.squeeze(b"coord"))
            .collect();
        let value = ($eval)(&$x, &z, $k);
        let mut first = None;
        for j in 0..=$count {
            let mut domain = *b"pcs37-runs-0000";
            domain[13] = $pass;
            domain[14] = j;
            let transcript = Transcript::new(&domain);
            let start = Instant::now();
            let (root, t) = ($commit)(&mut state, &mut $work)?;
            let commit = start.elapsed();
            let conversion = unsafe { gf37_basis_ns() } as f64 / 1e6;
            if let Some(r) = first {
                assert_eq!(root, r);
            } else {
                first = Some(root);
            }
            let mut prover_t = transcript.clone();
            let start = Instant::now();
            let phases = $pcs.prove_profiled(
                &$x,
                &state,
                &z,
                value,
                &mut proof,
                &mut $work,
                &mut prover_t,
            )?;
            let open = start.elapsed();
            let start = Instant::now();
            proof.write_bytes(&mut wire);
            let ser = start.elapsed();
            assert_eq!(wire.len(), proof.byte_len());
            let start = Instant::now();
            let mut decoded = $pcs.read_opening(&wire)?;
            let parse = start.elapsed();
            let start = Instant::now();
            assert!($pcs.verify(
                &root,
                &z,
                value,
                &decoded,
                &mut verifier,
                &mut transcript.clone()
            )?);
            let verify = start.elapsed();
            if j == 0 {
                let mut check = transcript.clone();
                assert!($pcs.verify(&root, &z, value, &decoded, &mut verifier, &mut check)?);
                assert_eq!(
                    check.squeeze::<B128>(b"post"),
                    prover_t.squeeze::<B128>(b"post")
                );
                decoded.columns[0] += B128::ONE;
                assert!(!matches!(
                    $pcs.verify(
                        &root,
                        &z,
                        value,
                        &decoded,
                        &mut verifier,
                        &mut transcript.clone()
                    ),
                    Ok(true)
                ));
                wire.push(0);
                assert!($pcs.read_opening(&wire).is_err());
                println!("checked,{},{},{},{:?},{:?}", $kind, $k, $pass, root, value);
            } else {
                println!(
                    "row,{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}",
                    $kind,
                    $k,
                    $pass,
                    j,
                    $q,
                    ms(t.encoding),
                    ms(t.leaves),
                    ms(t.parents),
                    ms(commit),
                    ms(phases.random_folds),
                    ms(phases.evaluation_fold),
                    ms(open),
                    ms(ser),
                    ms(parse),
                    ms(verify),
                    wire.len(),
                    proof.messages.len(),
                    proof.columns.len(),
                    proof.siblings.len(),
                    conversion
                );
            }
        }
        Ok(())
    }};
}
fn field<C: LinearCode, const R: usize>(
    code: C,
    kind: &str,
    q: usize,
    count: u8,
    pass: u8,
) -> Result<(), Error> {
    let k = code.dimension();
    let pcs = Brakedown::<C, R>::new(code, q, 1)?;
    assert_eq!(pcs.evaluations(), 1 << 25);
    let mut work = pcs.prover_workspace(1)?;
    // 64-byte alignment for both native encoders.
    let mut backing = vec![B128::ZERO; pcs.evaluations() + 4];
    let start = backing.as_ptr().align_offset(64);
    let x = &mut backing[start..start + pcs.evaluations()];
    fill(x);
    trials!(
        pcs,
        x,
        work,
        kind,
        k,
        q,
        count,
        pass,
        |x: &[B128], z: &[B128], _| field_value(x, z),
        |s, w| pcs.commit_profiled(x, s, w)
    )
}
fn packed<const R: usize, const G: usize>(k: usize, count: u8, pass: u8) -> Result<(), Error> {
    let pcs = NaturalSpinPcs::<R, G>::new(SpinCode::new(k, 271, 577)?, 2045, 1)?;
    let mode = if G >= 128 {
        HashLayout::Sweep
    } else {
        HashLayout::InPlace
    };
    let mut work = pcs.prover_workspace_for_mode(mode)?;
    work.set_commit_output_stores(hypercat::spin::SpinOutputStores::Fresh)?;
    work.proof.set_binary_fold_schedule(12)?;
    let mut x = pcs.input_buffer();
    assert_eq!(x.len(), 1 << 25);
    fill(&mut x);
    trials!(
        pcs,
        x,
        work,
        "bits",
        k,
        2045,
        count,
        pass,
        independent_value,
        |s, w| pcs
            .commit_profiled(&x, s, w, mode)
            .map(|(r, t)| (r, t.commit))
    )
}
fn main() -> Result<(), Error> {
    let a: Vec<_> = std::env::args().collect();
    let lg: u32 = a[2].parse().unwrap();
    let count: u8 = a[3].parse().unwrap();
    let pass: u8 = a[4].parse().unwrap();
    let k = 1usize << lg;
    println!("backend,{}", B128::backend_name());
    macro_rules! run {
        ($g:literal) => {
            match a[1].as_str() {
                "gf" => field::<_, $g>(Gf37::new(k, 271), "gf", 527, count, pass),
                "spin" => field::<_, $g>(SpinCode::new(k, 271, 577)?, "spin", 2045, count, pass),
                "bits" => packed::<{ 128 * $g }, $g>(k, count, pass),
                _ => panic!("encoder"),
            }
        };
    }
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap()
        .install(|| match lg {
            16 => run!(512),
            18 => run!(128),
            20 => run!(32),
            _ => panic!("length"),
        })
}
