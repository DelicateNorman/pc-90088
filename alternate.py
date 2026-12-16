"""Generate alternate implementations for the three programs. See README."""
from pathlib import Path


def transform(name,marker):
    s = Path(name+'.cpp').read_text()
    s = '#include <bitset>\n'+s
    s = s[:s.index('void generate(')] + local + s[s.index('void readinput()'):]
    s = s.replace('generate(v,0,0,0,0);', 'locals_alt(v);')
    s = s[:s.index('struct A{')] + s[s.index('struct Result'):]
    s = s.replace('struct System{', elim+'\nstruct System{')
    s = s.replace('for(int i=0;i<144;i++)lin.put(single(e[fr[i/36]][i%36],i));', 'lin.setup(fr);')
    s = s[:s.index('      A c=single')] + '      cols[j]=lin.project(e[out[i]][j]);\n' + s[s.index('    }\n    for(W word:'):]
    s = s[:s.index('    for(int t=0;t<n;t++){')] + '''    V base=v;
    for(V w0:lin.span){
      v=base^w0;
''' + s[s.index('      int total=w+wt(v);'):]
    s = s[:s.index(' struct Item')] + table + s[s.index(marker):]
    assert s.count('lin.setup') == s.count('lin.project') == s.count('locals_alt(v);') == 1
    Path('alt_'+name+'.cpp').write_text(s)


local=r'''// Enumerate supports of a fixed cardinality by the next-integer rule.
void locals_alt(int v){
 reverse(e[v],e[v]+36);
 for(int k=1;k<=7;k++){
    U x=(U(1)<<k)-1;
    while(x<(U(1)<<36)){
       int sy=0;
       for(U z=x;z;z&=z-1)sy^=e[v][countr_zero(z)].label;
       if(!sy)local[v].push_back({x,k});
       U a=x&(-x),b=x+a;
       x=b|(((b^x)>>2)/a);
    }
 }
}
'''
elim=r'''// Independent equation solver: row-reduce [free | identity] on check rows,
// starting at the last free variable. For a given outside syndrome this yields
// one solution, the remaining consistency checks, and the nullspace.
struct Elim {
 using Row=bitset<333>;
 Row a[189];
 int r=0,piv[189];
 vector<V> ker,span;
 int lab[144];
 int corr_tag(V v) {
    int t=0;
    for(int j=0;j<144;j++)if(bit(v,j))t^=lab[j];
    return t;
 }
 void setup(int* fr){
    for(int i=0;i<189;i++)a[i].set(144+i);
    for(int j=0;j<144;j++){
       Edge x=e[fr[j/36]][j%36];
       lab[j]=x.tag;
       for(int i=0;i<9;i++){
          a[9*(j/36)+i][j]=(x.label>>i)&1;
          a[36+9*x.dst+i][j]=(x.val>>i)&1;
       }
    }
    bool basic[144]{};
    for(int j=143;j>=0;j--){
       int p=r;
       while(p<189&&!a[p][j])p++;
       if(p==189)continue;
       swap(a[r],a[p]);
       for(int i=0;i<189;i++)if(i!=r&&a[i][j])a[i]^=a[r];
       basic[j]=true;piv[r++]=j;
    }
    span.push_back({});
    for(int j=0;j<144;j++)if(!basic[j]){
       V v{};
       flip(v,j);
       for(int i=0;i<r;i++)if(a[i][j])flip(v,piv[i]);
       check(!corr_tag(v));
       ker.push_back(v);
       int n=span.size();
       for(int t=0;t<n;t++)span.push_back(span[t]^v);
    }
    check(r>=135);
 }
 Data project(Edge x){
    Row b;
    for(int i=0;i<9;i++)if((x.val>>i)&1)b.set(180+9*x.dst+i);
    V v{};
    for(int i=0;i<r;i++)if((a[i]&b).count()%2)flip(v,piv[i]);
    U residual=0;
    for(int i=r;i<189;i++)if((a[i]&b).count()%2)residual|=U(1)<<(i-r);
    return {(residual<<2)|(x.tag^corr_tag(v)),v};
 }
};'''
table=r''' // Linear probing on the exact residual, one distinct slot per residual.
 struct Node {uint32_t value,prev;};
 struct Bucket {U residual;uint32_t first[4];};
 vector<Bucket> slots;
 vector<Node> nodes;
 vector<U> seen;
 unsigned filter;
 void init(unsigned budget){
    slots.assign(budget+budget/4+1,Bucket{UINT64_MAX,{}});
    nodes.clear();nodes.reserve(budget+1);nodes.push_back({});
    seen.assign(bit_ceil(budget)/8,0);
    filter=seen.size()-1;
 }
 void init(int,unsigned budget){init(budget);}
 static U hash2(U r){
    r^=r>>21;
    r*=0xd6e8feb86659fd93ULL;
    return r^(r>>32);
 }
 unsigned findslot(U r,U h)const{
    unsigned k=((h>>32)*slots.size())>>32;
    while(slots[k].residual!=UINT64_MAX&&slots[k].residual!=r){
       k++;if(k==slots.size())k=0;
    }
    return k;
 }
 void add(U key,uint32_t code){
    U r=key>>2,h=hash2(r);
    seen[h&filter]|=U(1)<<(h>>58);
    auto& b=slots[findslot(r,h)];
    b.residual=r;
    auto& idx=b.first[key%4];
    nodes.push_back({code,idx});idx=nodes.size()-1;
 }
 template<class Func> inline void probe(U key,Func visit){
    U r=key>>2,h=hash2(r);
    if(!((seen[h&filter]>>(h>>58))&1))return;
    auto &b=slots[findslot(r,h)];
    if(b.residual==UINT64_MAX)return;
    for(unsigned t=0;t<4;t++)if(t!=key%4)
      for(unsigned j=b.first[t];j;j=nodes[j].prev)visit(nodes[j].value);
 }
 template<class Func> inline void batch(U z,int i,int lo,int hi,Func visit){
    for(int j=lo;j<hi;j++){
       U h=hash2((z^keys[i][j])>>2);
       __builtin_prefetch(&seen[h&filter],0,0);
    }
    for(int j=lo;j<hi;j++)
       probe(z^keys[i][j],[&](uint32_t c){visit(j,c);});
 }
'''

if __name__=='__main__':
    for name, marker in [('first',' void low(){'),('last',' void triples('),('twelve',' void twelve(){')]:
        transform(name,marker)
