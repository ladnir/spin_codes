"""Apply the PCS adapter to an isolated git archive of Hypercat, once."""
from pathlib import Path

def update(filename, pairs):
    p = Path(filename)
    s = p.read_text()
    for a,b in pairs:
        assert s.count(a)==1, a
        s=s.replace(a,b)
    p.write_text(s)

update('hc/Cargo.toml', [('members = ["hypercat", "hypercat-bench", "shielded", "shielded-demo"]','members = ["hypercat"]')])
manifest=Path('hc/hypercat/Cargo.toml')
s=manifest.read_text().replace('"dep:blst-native", ','')
manifest.write_text(''.join(l for l in s.splitlines(True) if not l.startswith('blst-native =')))
p=Path('hc/hypercat/src/pcs/brakedown.rs')
s=p.read_text()
# The packed and ordinary arms both keep whole encoded rows and use the
# same strided BLAKE3 leaf compressor. Only the storage path changes.
old=s[s.index('        w.encoded\n            .par_chunks_mut'):s.index('        if let Some(start) = start {\n            timing.leaves')]
new="""        state.columns
            .par_chunks_mut(rows_per * self.n)
            .zip(input.par_chunks(rows_per * self.k))
            .zip(w.workers.par_iter_mut())
            .try_for_each(|((dest, src), work)| {
                for (y, x) in dest.chunks_exact_mut(self.n).zip(src.chunks_exact(self.k)) {
                    self.code.encode_storage(x, y, work)?;
                }
                Ok::<_, Error>(())
            })?;
        if let Some(start) = start {
            timing.encoding = start.elapsed();
        }
        let start = clock();
        state.encoded_lanes = 1;
        packed::spin_layout::hash_retained::<1>(
            &state.columns, self.n, R, &mut state.nodes[..self.n], true,
            if R == 32 { 0 } else { 2 });
"""
update(p,[
    (old,new),
    ('encoded: vec![B128::ZERO; R * self.n],','encoded: Vec::new(),'),
    ('let blocked = PACKED\n            && state.encoded_lanes != 0','let blocked = state.encoded_lanes != 0'),
    ('&& self.packed_groups.is_multiple_of(state.encoded_lanes)','&& (if PACKED {self.packed_groups} else {R}).is_multiple_of(state.encoded_lanes)'),
    ('let g = self.packed_groups;\n                let len = w.indices.len() * g;', 'let g = if PACKED {self.packed_groups} else {R};\n                let len = w.indices.len() * g;'),
    ('} else if PACKED {\n            gather::packed_columns(', '''} else if !PACKED && state.encoded_lanes == 1 {
            gather::packed_columns(&state.columns, &w.indices, self.n, R, 1, &mut proof.columns)?;
        } else if PACKED {
            gather::packed_columns('''),
    ('    type Workspace: Send;', '''    type Workspace: Send;
    /// Represent a committed row in the code-specific wire basis.
    fn encode_storage(&self,x: &[B128],y: &mut [B128],w: &mut Self::Workspace) -> Result<(),Error> {
        self.encode(x,y,w)
    }
    /// Decode only authenticated field columns. Never rewrite transcript bytes.
    fn column_dot(&self, a: &[B128], b: &[B128]) -> B128 { dot(a,b) }'''),
    ('if dot(coeffs, col) != w.encoded[j]', 'if self.code.column_dot(coeffs, col) != w.encoded[j]'),
    ('Prepared binary linear map, lifted to B128 by applying its XOR circuit.', 'Prepared B128-linear map. The binary packed variant requires BinaryLinearCode.'),
    ('#[cfg(feature = "bench-internals")]\n    pub fn commit_profiled', 'pub fn commit_profiled'),
    ('#[cfg(feature = "bench-internals")]\n    #[allow(clippy::too_many_arguments)]\n    pub fn prove_profiled', '#[allow(clippy::too_many_arguments)]\n    pub fn prove_profiled'),
    ('#[cfg(all(feature = "spin", feature = "bench-internals"))]\n    pub fn set_binary_fold_schedule', 'pub fn set_binary_fold_schedule'),
])

# SpinOutputStores::Fresh matches the disjoint
# planes in a commitment. The verifier keeps its default streaming policy.
update('hc/hypercat/native/spin/ffi.cpp',[
    ('stores>1','stores>2'),
    ('spin::OutputStores::Streaming:spin::OutputStores::Cached;', 'spin::OutputStores::Streaming:stores==1?spin::OutputStores::Cached:spin::OutputStores::Fresh;')])
update('hc/hypercat/src/spin.rs',[('Cached = 1,','Cached = 1,\n    /// Disjoint output planes.\n    Fresh = 2,')])
update('hc/hypercat/src/pcs/brakedown.rs',[
    ('    type Workspace = crate::spin::SpinWorkspace;', '''    type Workspace = crate::spin::SpinWorkspace;
    fn encode_storage(&self,x:&[B128],y:&mut[B128],w:&mut Self::Workspace)->Result<(),Error>{
        w.set_output_stores(crate::spin::SpinOutputStores::Fresh)?;
        self.encode(x,y,w)
    }'''),
    ('encoded: Vec::new(),','encoded: if R>=128 {vec![B128::ZERO; 2*self.n*(1+R/64)+4]} else {Vec::new()},'),
    ('''        packed::spin_layout::hash_retained::<1>(
            &state.columns, self.n, R, &mut state.nodes[..self.n], true,
            if R == 32 { 0 } else { 2 });''','''        if R>=128 {
            let i=w.encoded.as_ptr().align_offset(64);
            Blake3Many::default().hash_sweep_columns::<1>(
                canonical_bytes(&state.columns),self.n,R,&mut state.nodes[..self.n],
                canonical_bytes_mut(&mut w.encoded[i..]));
        } else {
            packed::spin_layout::hash_retained::<1>(
                &state.columns, self.n, R, &mut state.nodes[..self.n], true,0);
        }''')])

# Reuse the independent Boolean evaluation routine from the Hypercat pilot.
src=Path('spin_pipeline.rs').read_text()
Path('hc/hypercat/src/bin').mkdir(exist_ok=True)
Path('hc/hypercat/src/bin/pcs37.rs').write_text(Path('pcs37.rs').read_text()+'\n'+src[src.index('fn independent_value('):src.index('fn scalar_column<')].rstrip().rsplit('\n}',1)[0]+'\n}\n')
