"""Extend the pinned PCS benchmark in an isolated directory after prepare.py."""
from pathlib import Path
def replace(s,a,b):
    assert s.count(a)==1,a
    return s.replace(a,b)
p=Path("hc/hypercat/src/pcs/brakedown.rs")
s=p.read_text()
s=replace(s,'    type Workspace: Send;', '''    type Workspace: Send;
    fn use_field_pair(&self)->bool {false}
    fn field_pair(&self,_:&[B128],_:&[B128],_:&[B128],_:&mut[B128],_:&mut[B128],_:&mut Self::Workspace)->Result<(),Error>{
        Err(Error::InvalidParameter)
    }
    fn fixture_layout(&self,_:&mut[B128]) {}
''')
s=replace(s,'let paired = PACKED && folds != 0 && (w.binary_fold_schedule >= 8 || w.batch_opening);',
'''let field_pair = !PACKED && self.code.use_field_pair();
        if field_pair && folds!=1 {return Err(Error::InvalidParameter);}
        let paired = field_pair || (PACKED && folds != 0 && (w.binary_fold_schedule >= 8 || w.batch_opening));''')
s=replace(s,'''if paired && fold + 1 == folds {
                if field_random {''','''if paired && fold + 1 == folds {
                if field_pair {
                    self.code.field_pair(input,&w.coeffs,&w.row_weights,message,eval_message,&mut w.workers[0])?;
                } else if field_random {''')
p.write_text(s)
p=Path("hc/hypercat/src/bin/pcs37.rs")
s=Path('pcs37.rs').read_text()
s=replace(s,'    fn gf37_basis_ns()', '''    fn setup_time()->u64;
    fn direct_row(plan:*const c_void,w:*mut c_void,x:*const B128,y:*mut B128)->i32;
    fn combine(mode:i32,to:*const u64,from:*const u64,src:*const B128,alpha:*const B128,beta:*const B128,
               a:*mut B128,b:*mut B128,rows:usize,k:usize,keys:*mut c_void)->i32;
    fn gf37_basis_ns()''')
s=replace(s,'struct Gf37 {','struct Gf37 {\n    mode:i32,')
s=replace(s,'struct Work(NonNull<c_void>);','''#[repr(C,align(64))]
struct Key([u8;256]);
struct Work(NonNull<c_void>,Vec<Key>);''')
s=replace(s,'fn new(k: usize, seed: u32)', 'fn new(k: usize, seed: u32,mode:i32)')
s=replace(s,'        Self {\n            k,','        Self {\n            mode,k,')
s=replace(s,'.map(Work)','.map(|p|Work(p,(0..((1<<25)/self.k)).map(|_|Key([0;256])).collect()))')
s=replace(s,'        self.apply(x, y, w, true)', '''        if self.mode<2 {return self.apply(x,y,w,true);}
        if x.len()!=self.k || y.len()!=self.k*2 {return Err(Error::InvalidParameter)}
        // SAFETY: exact record extents. Native side checks alignment and workspace.
        let rc=unsafe{direct_row(self.plan.as_ptr(),w.0.as_ptr(),x.as_ptr(),y.as_mut_ptr())};
        if rc==0{Ok(())}else{Err(Error::InvalidParameter)}
    }
    fn fixture_layout(&self,x:&mut[B128]){
        if self.mode>=2 {
            assert!(x.len().is_multiple_of(64));
            // SAFETY: in place on complete 64-element tiles. Fixture construction
            // models a source that already speaks the tower representation.
            unsafe{gf37_basis(self.to.as_ptr(),x.as_ptr(),x.as_mut_ptr(),x.len());}
        }
    }
    fn use_field_pair(&self)->bool{self.mode!=0}
    fn field_pair(&self,x:&[B128],c:&[B128],d:&[B128],a:&mut[B128],b:&mut[B128],w:&mut Work)->Result<(),Error>{
        if c.len()!=w.1.len() || a.len()!=self.k{return Err(Error::InvalidParameter);}
        fold(self.mode,self.to.as_ptr(),self.from.as_ptr(),x,c,d,a,b,w.1.as_mut_ptr().cast())
''')
s=replace(s,'fn fill(x:', '''fn fold(mode:i32,to:*const u64,from:*const u64,x:&[B128],c:&[B128],d:&[B128],a:&mut[B128],b:&mut[B128],keys:*mut c_void)->Result<(),Error>{
    if a.len()!=b.len() || c.len()!=d.len() || x.len()!=a.len()*c.len() {return Err(Error::InvalidParameter);}
    // SAFETY: private callers provide 256-byte keys for each row in tower
    // mode. Canonical mode never reads matrices or key scratch.
    let rc=unsafe{combine(mode,to,from,x.as_ptr(),c.as_ptr(),d.as_ptr(),a.as_mut_ptr(),b.as_mut_ptr(),c.len(),a.len(),keys)};
    if rc==0{Ok(())}else{Err(Error::InvalidParameter)}
}
struct FastSpin(SpinCode);
impl LinearCode for FastSpin{
    type Workspace=hypercat::spin::SpinWorkspace;
    fn dimension(&self)->usize{self.0.dimension()}
    fn length(&self)->usize{self.0.length()}
    fn identifier(&self)->[u8;32]{self.0.identifier()}
    fn workspace(&self)->Result<Self::Workspace,Error>{self.0.workspace()}
    fn encode(&self,x:&[B128],y:&mut[B128],w:&mut Self::Workspace)->Result<(),Error>{self.0.encode(x,y,w)}
    fn encode_storage(&self,x:&[B128],y:&mut[B128],w:&mut Self::Workspace)->Result<(),Error>{self.0.encode_storage(x,y,w)}
    fn use_field_pair(&self)->bool{true}
    fn field_pair(&self,x:&[B128],c:&[B128],d:&[B128],a:&mut[B128],b:&mut[B128],_:&mut Self::Workspace)->Result<(),Error>{
        fold(1,std::ptr::null(),std::ptr::null(),x,c,d,a,b,std::ptr::null_mut())
    }
}
fn fill(x:''')
s=replace(s,'        let mut first = None;', '''        let t0=Instant::now();
        $pcs.code().fixture_layout($x);
        println!("fixture,{},{},{}",$kind,$k,ms(t0.elapsed()));
        let mut first = None;''')
s=replace(s,'            if j == 0 {','''            println!("wire,{},{},{},{},{},{}",$kind,$k,$pass,j,blake3::hash(&wire),unsafe{setup_time()} );
            if j == 0 {''')
s=s[:s.index('fn packed<')]+s[s.index('fn main()'):]
s=replace(s,'Gf37::new(k, 271)','Gf37::new(k, 271,0)')
s=replace(s,'                "bits" => packed::<{ 128 * $g }, $g>(k, count, pass),','''                "fastspin"=>field::<_,$g>(FastSpin(SpinCode::new(k,271,577)?),"fastspin",2045,count,pass),
                tag if tag.starts_with('t')=>field::<_,$g>(Gf37::new(k,271,tag[1..].parse().unwrap()),tag,527,count,pass),''')
s=replace(s,'        packed::{natural::NaturalSpinPcs, spin_layout::HashLayout},','')
p.write_text(s)
