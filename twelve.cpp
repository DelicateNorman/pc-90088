// PC-90088. Read 17 x 36 records in one orientation. C++20.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <omp.h>
using namespace std;
using U=uint64_t;
using V=array<U,3>;
V operator^(V v,const V&w){for(int i=0;i<3;i++)v[i]^=w[i];return v;}
bool bit(const V&v,int k){return (v[k/64]>>(k%64))&1;}
void flip(V&v,int k){v[k/64]^=U(1)<<(k%64);}
int wt(const V&v){return popcount(v[0])+popcount(v[1])+popcount(v[2]);}
void check(bool ok){if(!ok)abort();}
struct Edge{unsigned label,dst,val,tag,q;};
Edge e[17][36];
struct W{U support;int weight;};
vector<W> local[17];
constexpr int last[]={0,0,0,48,228,948,4668,20508};
void generate(int v,int start,int syndrome,U mask,int d){
 if(!syndrome&&d)local[v].push_back({mask,d});
 if(d==7)return;
 for(int i=start;i<36;i++)
    generate(v,i+1,syndrome^e[v][i].label,mask|(U(1)<<i),d+1);
}
void readinput(){
 for(auto& row:e)for(auto& l:row){
  check(scanf("%u%u%u%u%u",&l.label,&l.dst,&l.val,&l.tag,&l.q)==5);
  check(l.label>0&&l.label<512&&l.dst<17&&l.val>0&&l.val<512&&l.tag<4&&l.q<612);
 }
 for(int v=0;v<17;v++){
   generate(v,0,0,0,0);
   sort(local[v].begin(),local[v].end(),[](W a,W b){return pair(a.weight,a.support)<pair(b.weight,b.support);});
   for(int k=1;k<=7;k++)check(count_if(local[v].begin(),local[v].end(),[k](W w){return w.weight<=k;})==last[k]);
 }
}
int rot(int m,int i){return ((m<<i)|(m>>(17-i)))&131071;}
int canon(int m){
 int r=m;
 for(int i=1;i<17;i++)r=min(r,rot(m,i));
 return r;
}
struct A{V sy,rep;unsigned tag;
 A operator^(const A&b)const{return {sy^b.sy,rep^b.rep,tag^b.tag};}
};
A single(Edge l,int i=-1){
 A a{};a.tag=l.tag;
 for(int k=0;k<9;k++){
    if(l.val>>k&1)flip(a.sy,36+9*l.dst+k);
    if(i>=0&&(l.label>>k&1))flip(a.sy,i/36*9+k);
 }
 if(i>=0)flip(a.rep,i);
 return a;
}
struct Elim{
 A B[189]{};
 vector<V> ker;
 A reduce(A a){
    for(int k=0;k<189;k++)if(bit(a.sy,k)&&bit(B[k].sy,k))a=a^B[k];
    return a;
 }
 void put(A a){
    a=reduce(a);
    for(int k=0;k<189;k++)if(bit(a.sy,k)){
       check(!bit(B[k].sy,k));B[k]=a;return;
    }
    check(!a.tag);
    ker.push_back(a.rep);
 }
 U key(A a){
    a=reduce(a);
    U r=0;
    for(int k=0;k<189;k++)if(!bit(B[k].sy,k))r=(r<<1)|bit(a.sy,k);
    return (r<<2)|a.tag;
 }
};
struct Result{U stored=0,probed=0,possible=0,assignments=0,boundary=0;};
struct Data{U key; V corr;};
int cut=39;
using Quad=array<int,4>;
struct Rows{vector<Quad> put,ask;};
Rows jobs[131072];
void schedule(){
 FILE *f=fopen("quads.dat","r");check(f!=nullptr);
 int m,s;
 while(fscanf(f,"%d %d",&m,&s)==2){
    check(m>0&&m<131072&&canon(m)==m&&popcount(unsigned(m))==4);
    check(s==0||s==1);
    Quad q;
    int mask=0;
    for(int &i:q){
       check(fscanf(f,"%d",&i)==1&&i>=0&&i<13&&!(mask>>i&1));mask|=1<<i;
    }
    (s?jobs[m].ask:jobs[m].put).push_back(q);
 }
 check(feof(f));fclose(f);
}
struct System{
 int F,fr[4],out[13],pos[17];
 Elim lin{};
 vector<Data> data[13];
 vector<U> keys[13];
 Result stat[14]{};
 System(int f):F(f){
   int a=0,b=0;
   for(int v=0;v<17;v++)if(f>>v&1)fr[a++]=v;
   else{pos[v]=b;out[b++]=v;}
   check(a==4&&b==13);
   for(int i=0;i<144;i++)lin.put(single(e[fr[i/36]][i%36],i));
   check(lin.ker.size()<=9);
   for(int i=0;i<13;i++){
    Data cols[36];
    for(int j=0;j<36;j++){
      A c=single(e[out[i]][j]);
      cols[j]={lin.key(c),lin.reduce(c).rep};
    }
    for(W word:local[out[i]]){
      Data d{};
      for(U m=word.support;m;m&=m-1){
        auto &c=cols[countr_zero(m)];
        d.key^=c.key;d.corr=d.corr^c.corr;
      }
      data[i].push_back(d);keys[i].push_back(d.key);
    }
   }
 }
 void test(int size,const int* a,const int* b){
    unsigned used=0;
    V v{};
    int w=0;
    U key=0;
    for(int k=0;k<size-4;k++){
       int i=a[k],j=b[k];
       if(used>>i&1)return;
       used|=1u<<i;
       auto &d=data[i][j];key^=d.key;v=v^d.corr;
       w+=local[out[i]][j].weight;
    }
    check(key>0&&key<4);
    auto &s=stat[size];
    s.possible++;
    int n=1<<lin.ker.size();s.assignments+=n;
    for(int t=0;t<n;t++){
      if(t)v=v^lin.ker[countr_zero((unsigned)t)];
      int total=w+wt(v);
      if(total==40)s.boundary++;
      if(total<=cut){
       #pragma omp critical
       {
        printf("HIT %d F %d s %d:",total,F,size);
        for(int i=0;i<144;i++)if(bit(v,i))printf(" %d",e[fr[i/36]][i%36].q);
        for(int k=0;k<size-4;k++)for(U m=local[out[a[k]]][b[k]].support;m;m&=m-1)
          printf(" %d",e[out[a[k]]][countr_zero(m)].q);
        puts("");fflush(stdout);exit(2);
       }
      }
    }
 }
 struct Item{U key;uint32_t code,next;};
 vector<Item> mem;
 vector<array<uint32_t,4>> head;
 vector<U> seen;
 unsigned mask,filter;
 static U hashkey(U x){
    U h=(x>>2)*0x9e3779b97f4a7c15ULL;
    return h^(h>>33);
 }
 void init(unsigned budget){
    unsigned bins=bit_ceil(budget)/4;
    head.assign(bins,{});mask=bins-1;
    seen.assign(bins,0);filter=bins-1;
    mem.clear();mem.reserve(budget+1);mem.push_back({});
 }
 void add(U key,uint32_t code){
    U h=hashkey(key);
    unsigned k=(h>>32)&filter;
    for(int i=0;i<3;i++)seen[k]|=U(1)<<(4*((h>>(4*i))&15)+(key&3));
    auto &b=head[h&mask][key&3];
    auto t=uint32_t(mem.size());
    mem.push_back({key,code,b});b=t;
 }
 template<class Func> inline void probe(U key,Func visit){
    U h=hashkey(key);
    U b=seen[(h>>32)&filter];
    unsigned tags=15&~(1u<<(key&3));
    for(int i=0;i<3;i++)tags&=b>>(4*((h>>(4*i))&15));
    for(;tags;tags&=tags-1)
    for(auto k=head[h&mask][countr_zero(tags)];k;k=mem[k].next){
       auto &e=mem[k];
       auto x=key^e.key;
       if(x&&x<4)visit(e.code);
    }
 }
 template<class Func> inline void batch(U z,int i,int lo,int hi,Func visit){
    for(int j=lo;j<hi;j++){
       U h=hashkey(z^keys[i][j]);
       __builtin_prefetch(&seen[(h>>32)&filter],0,0);
    }
    for(int j=lo;j<hi;j++)
       probe(z^keys[i][j],[&](uint32_t c){visit(j,c);});
 }
 void twelve(){
    auto &todo=jobs[F];
    check(todo.put.size()<=32&&!todo.put.empty()&&!todo.ask.empty());
    init(todo.put.size()*48*48*48*48);
    for(unsigned t=0;t<todo.put.size();t++){
       auto &a=todo.put[t];
       for(int p=0;p<48;p++)for(int q=0;q<48;q++)for(int r=0;r<48;r++)for(int s=0;s<48;s++){
          add(keys[a[0]][p]^keys[a[1]][q]^keys[a[2]][r]^keys[a[3]][s],(t<<24)|(p<<18)|(q<<12)|(r<<6)|s);
          stat[12].stored++;
       }
    }
    for(auto &y:todo.ask){
       stat[12].probed+=48*48*48*48;
       for(int p=0;p<48;p++)for(int q=0;q<48;q++)for(int r=0;r<48;r++)
          batch(keys[y[0]][p]^keys[y[1]][q]^keys[y[2]][r],y[3],0,48,[&](int s,int c){
              auto &x=todo.put[c>>24];
              int a[]={y[0],y[1],y[2],y[3],x[0],x[1],x[2],x[3]};
              int b[]={p,q,r,s,(c>>18)&63,(c>>12)&63,(c>>6)&63,c&63};test(12,a,b);
          });
    }
 }
 void report(int l,int u){
    #pragma omp critical
    {
      for(int i=l;i<=u;i++){
         auto &s=stat[i];
         printf("%d %zu %d %lu %lu %lu %lu %lu\n",F,lin.ker.size(),i,s.stored,s.probed,s.possible,s.assignments,s.boundary);
      }
      fflush(stdout);
    }
 }
};
int main(int argc,char**argv){
 check(argc<=3);
 int only=argc>=2?stoi(argv[1]):0;
 if(argc>=3)cut=stoi(argv[2]);
 check((only==0||(only>0&&only<131072&&popcount(unsigned(only))==4&&canon(only)==only))&&cut>=1&&cut<=40);
 schedule();readinput();
 vector<int> reps;
 for(int i=0;i<131072;i++)if(popcount(unsigned(i))==4&&i==canon(i))reps.push_back(i);
 check(reps.size()==140);
 #pragma omp parallel for schedule(dynamic)
 for(int f:reps){
    if(only&&only!=f)continue;
    System y(f);
    y.twelve();y.report(12,12);
 }
 puts("DONE 12");
}
