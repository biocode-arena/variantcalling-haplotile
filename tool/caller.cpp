#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;
static string refseq;
static int platform=0; // 0: Illumina, 1: HiFi, 2: ONT
static int TILE=100000;
static constexpr int minimum_depth=2;
static double qerr[256];
static constexpr double snp_prior=6.0,snp_qual=10.0;
static constexpr double gap_prior=5.0,gap_qual=8.0;
static int bcode(char c) {return c=='A'?0:c=='C'?1:c=='G'?2:c=='T'?3:4;}
static const char* bases="ACGTN";
static uint32_t u32(const char* p) { uint32_t x;memcpy(&x,p,4);return x; }
struct PackedSequence {
 string packed;int length=0;
 void assign(const char*data,int n){length=n;packed.assign(data,(n+1)/2);}
 int size()const{return length;}
 char operator[](int k)const{static const char*decode="=ACMGRSVTWYHKDBN";return decode[((unsigned char)packed[k/2]>>((1-k%2)*4))&15];}
 string substr(int p,int n)const{n=min(n,length-p);string s(n,'N');for(int j=0;j<n;j++)s[j]=(*this)[p+j];return s;}
};
struct Read {int pos,end,mate,flag,mq; uint64_t id; PackedSequence seq;string qual; vector<uint32_t> cigar;};
static vector<Read> reads;
struct Variant {int p;string r,a; bool operator<(const Variant&o)const{return tie(p,r,a)<tie(o.p,o.r,o.a);} bool operator==(const Variant&o)const{return p==o.p&&r==o.r&&a==o.a;}};
struct Evidence {int n=0; vector<int> ids;};
struct Call {int p;string r;vector<string>a;int g1,g2;double qual,gq;int dp;vector<int>ad;string info;};
struct Pile {int n[4]={0};int del=0;};
static void normalize(Variant&v) {
 while(v.r.size()>1&&v.a.size()>1&&v.r.back()==v.a.back()){v.r.pop_back();v.a.pop_back();}
 if(v.r.size()!=v.a.size()){
 int k=0;
 while(v.p>0&&v.r.back()==v.a.back()&&k++<2000){char c=refseq[v.p-1];v.r.pop_back();v.a.pop_back();v.r.insert(v.r.begin(),c);v.a.insert(v.a.begin(),c);--v.p;}
 }
 while(v.r.size()>1&&v.a.size()>1&&v.r[0]==v.a[0]){v.r.erase(0,1);v.a.erase(0,1);++v.p;}
}
static double logadd(double a,double b) {double m=max(a,b);return m+log(exp(a-m)+exp(b-m));}
static bool strand_bad(int af,int ar,int rf,int rr) {
 if(af+ar<5||rf+rr<5)return false;
 // Binomial tail conditioned approximately on the other allele's orientation.
 double p=(rf+1.0)/(rf+rr+2.0);
 if(af==0&&pow(1-p,ar)<0.0003)return true;
 if(ar==0&&pow(p,af)<0.0003)return true;
 return false;
}
static void read_bam() {
 char hdr[4];if(fread(hdr,1,4,stdin)!=4||memcmp(hdr,"BAM\1",4))throw runtime_error("Invalid BAM stream");
 int32_t l;fread(&l,4,1,stdin);string h(l,' ');fread(h.data(),1,l,stdin);
 istringstream hs(h);string line;
 while(getline(hs,line))if(line.rfind("@RG\t",0)==0){size_t s=line.find("\tPL:");if(s!=string::npos){string pl=line.substr(s+4);pl=pl.substr(0,pl.find('\t'));if(pl=="PACBIO")platform=1;if(pl=="ONT")platform=2;break;}}
 int32_t nr;fread(&nr,4,1,stdin);int target=-1;
 for(int i=0;i<nr;i++){fread(&l,4,1,stdin);string n(l,' ');fread(n.data(),1,l,stdin);fread(&l,4,1,stdin);if(n==string("chr20\0",6))target=i;}
 vector<char>b;
 while(fread(&l,4,1,stdin)==1){if(l<32||l>100000000)throw runtime_error("Bad BAM record length");b.resize(l);if(fread(b.data(),1,l,stdin)!=(size_t)l)throw runtime_error("Truncated BAM");char*p=b.data();
 int rid=(int)u32(p),pos=(int)u32(p+4),flag=u32(p+12)>>16,mq=(u32(p+8)>>8)&255,nc=u32(p+12)&65535,nl=u32(p+8)&255,ns=u32(p+16);
 if(rid!=target||pos<0||(flag&(4|256|512|1024))||((flag&2048)&&(platform==0||mq<10))||ns<20)continue;
 if(32LL+nl+4LL*nc+(ns+1)/2+ns>l)continue;
 Read r;r.pos=pos;r.flag=flag;r.mq=(flag&2048)?min(mq,30):mq;r.mate=(int)u32(p+24);r.end=pos;r.id=1469598103934665603ULL;
 for(int j=0;j<nl-1;j++)r.id=(r.id^(unsigned char)p[32+j])*1099511628211ULL;
 r.cigar.resize(nc);memcpy(r.cigar.data(),p+32+nl,4*nc);
 const char*sp=p+32+nl+4*nc;const char* qp=sp+(ns+1)/2;
 if(nc==2&&(r.cigar[0]&15)==4&&(r.cigar[1]&15)==3){
  const char*tag=qp+ns,*limit=p+l;
  while(tag+3<=limit){char a=tag[0],b=tag[1],type=tag[2];tag+=3;int size=0;
   if(type=='A'||type=='c'||type=='C')size=1;else if(type=='s'||type=='S')size=2;else if(type=='i'||type=='I'||type=='f')size=4;else if(type=='d')size=8;
   else if(type=='Z'||type=='H'){const void*z=memchr(tag,0,limit-tag);if(!z)break;tag=(const char*)z+1;continue;}
   else if(type=='B'){if(tag+5>limit)break;char sub=tag[0];uint32_t count=u32(tag+1);int width=(sub=='c'||sub=='C')?1:(sub=='s'||sub=='S')?2:4;if(count>(uint32_t)((limit-tag-5)/width))break;
    if(a=='C'&&b=='G'&&sub=='I'){r.cigar.resize(count);memcpy(r.cigar.data(),tag+5,count*4);}
    tag+=5+count*width;continue;
   }else break;
   if(tag+size>limit)break;
   tag+=size;
  }
 }
 for(uint32_t c:r.cigar){int op=c&15,n=c>>4;if(op==0||op==2||op==3||op==7||op==8)r.end+=n;}
 if(r.end>int(refseq.size())||r.end<=pos)continue;
 r.seq.assign(sp,ns);r.qual.assign(qp,ns);
 for(int j=0;j<ns;j++)if((unsigned char)r.qual[j]==255)r.qual[j]=platform==1?30:platform==2?15:25;
 reads.push_back(move(r));
 }
 if(platform==0){
  unordered_map<uint64_t,array<int,2>>low;
  for(int i=0;i<(int)reads.size();i++)if(reads[i].mq<25&&(reads[i].flag&2)){auto it=low.find(reads[i].id);if(it==low.end())low.emplace(reads[i].id,array<int,2>{i,-1});else it->second[1]=i;}
  long rescued=0;
  for(int i=0;i<(int)reads.size();i++)if(reads[i].mq>=30&&(reads[i].flag&2)){auto it=low.find(reads[i].id);if(it==low.end())continue;for(int j:it->second)if(j>=0&&j!=i&&reads[j].mate==reads[i].pos&&reads[i].mate==reads[j].pos&&abs(reads[j].pos-reads[i].pos)<2000){reads[j].mq=max(reads[j].mq,min(reads[i].mq,40));rescued++;}}
  if(rescued)cerr<<"Rescued mapping evidence for "<<rescued<<" mate-anchored reads\n";
 }
 reads.erase(remove_if(reads.begin(),reads.end(),[](const Read&r){return r.mq<1;}),reads.end());
 cerr<<"Loaded "<<reads.size()<<" eligible alignments, platform="<<(platform==0?"ILLUMINA":platform==1?"PACBIO":"ONT")<<"\n";
}

struct ClipRescue {int op=0,gap=0,prefix=0,post=0;double score=-1e9;};
static ClipRescue find_clip_gap(const string&query,const string&extension) {
 ClipRescue best;int n=query.size();if(n<18||extension.size()<18)return best;
 auto seed_ok=[](const string&s){int mask=0;for(char c:s){int b=bcode(c);if(b>3)return false;mask|=1<<b;}return __builtin_popcount((unsigned)mask)>=3;};
 auto score=[&](int s,int gap,int op){
  int q0=s+(op==1?gap:0),r0=s+(op==2?gap:0),post=n-q0;
  if(post<15||r0+post>(int)extension.size())return;
  int bad=0;for(int j=0;j<post;j++)bad+=query[q0+j]!=extension[r0+j];if(bad>3||bad>.08*post)return;
  double val=2.*(s+post)-7.*bad-4.-.03*gap;
  if(val>best.score)best={op,gap,s,post,val};
 };
 for(int s=0;s<=min(12,n-18);s++){
  if(s&&query[s-1]!=extension[s-1])break;
  for(int offset=0;offset<=32;offset+=4){
   if(s+offset+15>n)break;
   if(s+offset+15<=(int)extension.size()){
    string seed=extension.substr(s+offset,15);
    if(seed_ok(seed)){size_t j=query.find(seed,s+offset+1);int tries=0;while(j!=string::npos&&tries++<3){int gap=(int)j-s-offset;if(gap>100)break;score(s,gap,1);j=query.find(seed,j+1);}}
   }
   string seed=query.substr(s+offset,15);
   if(seed_ok(seed)){size_t j=extension.find(seed,s+offset+1);int tries=0;while(j!=string::npos&&tries++<3){int gap=(int)j-s-offset;if(gap>100)break;score(s,gap,2);j=extension.find(seed,j+1);}}
  }
 }
 int mm=0;for(int j=0;j<min(n,(int)extension.size());j++)mm+=query[j]!=extension[j];double nullscore=2.*n-7.*mm;
 if(best.score<nullscore+5)best.gap=0;
 return best;
}
static void append_cigar(vector<uint32_t>&v,int n,int op){if(n<=0)return;if(!v.empty()&&(v.back()&15)==(unsigned)op)v.back()+=n<<4;else v.push_back((n<<4)|op);}
static int rescue_read_clips(Read&r) {
 if(platform!=0||r.mq<15||!(r.flag&2)||r.cigar.size()<2)return 0;
 int n=r.seq.size(),soft=0;for(auto c:r.cigar)if((c&15)==4)soft+=c>>4;if(n-soft<60)return 0;
 int rescued=0;
 for(int side=0;side<2;side++){
  int k=side==0?(int)r.cigar.size()-1:0;while(k>=0&&k<(int)r.cigar.size()&&(r.cigar[k]&15)==5)k+=side==0?-1:1;
  if(k<0||k>=(int)r.cigar.size()||(r.cigar[k]&15)!=4)continue;
  int clip=r.cigar[k]>>4;if(clip<18||clip>120)continue;
  int inner=k+(side==0?-1:1);if(inner<0||inner>=(int)r.cigar.size()||((r.cigar[inner]&15)!=0&&(r.cigar[inner]&15)!=7&&(r.cigar[inner]&15)!=8))continue;
  string query=r.seq.substr(side==0?n-clip:0,clip);int quality=0;for(int i=0;i<clip;i++)quality+=(unsigned char)r.qual[(side==0?n-clip:0)+i];if(quality<18*clip)continue;
  string extension;
  if(side==0)extension=refseq.substr(r.end,min(clip+100,(int)refseq.size()-r.end));
  else{int left=max(0,r.pos-clip-100);extension=refseq.substr(left,r.pos-left);reverse(extension.begin(),extension.end());reverse(query.begin(),query.end());}
  auto hit=find_clip_gap(query,extension);if(!hit.gap)continue;
  int extent=hit.prefix+hit.post+(hit.op==2?hit.gap:0);
  if((side==0&&r.end+extent>(int)refseq.size())||(side==1&&r.pos<extent))continue;
  vector<uint32_t>cg;cg.reserve(r.cigar.size()+3);
  if(side==0){
   for(int j=0;j<k;j++)cg.push_back(r.cigar[j]);
   append_cigar(cg,hit.prefix,0);append_cigar(cg,hit.gap,hit.op);append_cigar(cg,hit.post,0);for(int j=k+1;j<(int)r.cigar.size();j++)cg.push_back(r.cigar[j]);r.end+=extent;
  }else{
   for(int j=0;j<k;j++)cg.push_back(r.cigar[j]);
   append_cigar(cg,hit.post,0);append_cigar(cg,hit.gap,hit.op);append_cigar(cg,hit.prefix,0);for(int j=k+1;j<(int)r.cigar.size();j++){int op=r.cigar[j]&15,n=r.cigar[j]>>4;append_cigar(cg,n,op);}r.pos-=extent;
  }
  r.cigar=move(cg);rescued++;
 }
 return rescued;
}
static void rescue_clips() {
 if(platform!=0)return;
 long rescued=0;
 #pragma omp parallel for reduction(+:rescued) schedule(dynamic,512)
 for(int i=0;i<(int)reads.size();i++)rescued+=rescue_read_clips(reads[i]);
 if(rescued)cerr<<"Locally aligned "<<rescued<<" clipped read ends\n";
}

struct Segment {int l=0,r=0,q0=-1,q1=-1;};
static bool extract_segment(const Read&rd,int l,int r,Segment&z) {
 l=max(l,rd.pos);r=min(r,rd.end);int x=rd.pos,q=0;z.q0=-1;z.q1=-1;
 for(uint32_t c:rd.cigar){int n=c>>4,op=c&15;
  if(op==0||op==7||op==8){
   if(x+n>l&&x<r){int a=max(x,l),b=min(x+n,r);if(z.q0<0){z.q0=q+a-x;z.l=a;}z.q1=q+b-x;z.r=b;}
   x+=n;q+=n;
  }else if(op==1){if(z.q0>=0&&x<r)z.q1=q+n;q+=n;}else if(op==2||op==3)x+=n;else if(op==4)q+=n;
  if(x>=r)break;
 }
 return z.q0>=0&&z.q1>z.q0&&z.r>z.l;
}
static float align_score(const Read&rd,const Segment&z,const string&hap) {
 int n=z.q1-z.q0,m=hap.size();if(n>1200||m>1200)return -1e6;
 float go=platform==2?-4.2f:platform==1?-7.0f:-7.5f,ge=platform==2?-1.0f:-1.5f;
 const float neg=-1e20f;
 vector<float> prev(m+1,neg),curr(m+1,neg),del(m+1,neg);prev[0]=0;
 for(int j=1;j<=m;j++)prev[j]=go+(j-1)*ge;
 int band=max(18,abs(n-m)+10);
 for(int i=1;i<=n;i++){
  int jlo=max(1,i-band),jhi=min(m,i+band);fill(curr.begin(),curr.end(),neg);curr[0]=go+(i-1)*ge;float ins=neg;
  char base=rd.seq[z.q0+i-1];double er=min(.75,max(platform==2?.012:platform==1?.001:.0008,qerr[(unsigned char)rd.qual[z.q0+i-1]]));
  float match=log(1-er),mismatch=log(er/3);
  for(int j=jlo;j<=jhi;j++){
   del[j]=max(prev[j]+go,del[j]+ge);ins=max(curr[j-1]+go,ins+ge);
   curr[j]=max(prev[j-1]+(base==hap[j-1]?match:mismatch),max(del[j],ins));
  }
  swap(prev,curr);
 }
 return prev[m];
}
static int repeat_right(const Variant&v) {
 if(v.r.size()==v.a.size())return v.p+v.r.size();
 string motif=v.r.size()>v.a.size()?v.r.substr(1):v.a.substr(1);
 int p=v.p+v.r.size(),k=0;
 while(p<(int)refseq.size()&&refseq[p]==motif[k%motif.size()]&&k<300){p++;k++;}
 return p;
}
struct HPRun {int p,n;char base;array<uint16_t,25>counts{};};
static vector<HPRun> hp_train;
static double hp_model[101][126];
static double hp_del_rate=.020,hp_ins_rate=.007;
static constexpr double hp_qual=4.0;
static bool hp_variant(const Variant&v,int&start,int&len,char&base,int&delta) {
 if(v.r.size()==v.a.size())return false;
 const string&longer=v.r.size()>v.a.size()?v.r:v.a;
 if(min(v.r.size(),v.a.size())!=1||longer.size()<2)return false;
 base=longer[1];for(int j=2;j<(int)longer.size();j++)if(longer[j]!=base)return false;
 start=v.p+1;if(start>=(int)refseq.size()||refseq[start]!=base)return false;
 while(start>0&&refseq[start-1]==base)start--;
 int end=start;while(end<(int)refseq.size()&&refseq[end]==base)end++;
 len=end-start;delta=(int)v.a.size()-(int)v.r.size();
 return start>0&&v.p==start-1&&len>=3&&len<=100&&len+delta>=0;
}
static int hp_observation(const Read&rd,int start,int len,char base) {
 if(rd.pos>start-15||rd.end<start+len+15)return -1;
 int x=rd.pos,q=0,obs=len;
 for(auto c:rd.cigar){int n=c>>4,op=c&15;
  if(op==0||op==7||op==8){x+=n;q+=n;}
  else if(op==1){if(x>=start&&x<=start+len){for(int j=0;j<n;j++)if(rd.seq[q+j]!=base)return -1;obs+=n;}q+=n;}
  else if(op==2){if(x<start+len&&x+n>start){if(x<start||x+n>start+len)return -1;obs-=n;}x+=n;}
  else if(op==3){if(x<start+len&&x+n>start)return -1;x+=n;}
  else if(op==4)q+=n;
  if(x>start+len)break;
 }
 return obs>=0&&obs<=200?obs:-1;
}
static double hp_poisson(int l,int obs) {
 double ld=max(.005,hp_del_rate*l),li=max(.003,hp_ins_rate*l),sum=0;
 int delta=obs-l;
 for(int d=0;d<=40;d++){int i=d+delta;if(i<0||i>40)continue;double logp=-ld-li+d*log(ld)-lgamma(d+1.)+i*log(li)-lgamma(i+1.);sum+=exp(logp);}
 return max(1e-7,sum);
}
static void learn_hp_model() {
 if(platform!=2)return;
 int stride=max(1,(int)refseq.size()/4000000);
 for(int p=0;p<(int)refseq.size();){int e=p+1;while(e<(int)refseq.size()&&refseq[e]==refseq[p])e++;
  if(e-p>=3&&e-p<=70&&bcode(refseq[p])<4&&(uint32_t(p)*2654435761U)%stride==0){hp_train.push_back({p,e-p,refseq[p],{}});}
  p=e;
 }
 vector<int>positions;for(auto&h:hp_train)positions.push_back(h.p);
 // Observe sampled homopolymers in one linear pass over each read's CIGAR.
 for(auto&rd:reads){if(rd.mq<20||(rd.flag&2048))continue;
  int a=lower_bound(positions.begin(),positions.end(),rd.pos+3)-positions.begin(),b=lower_bound(positions.begin(),positions.end(),rd.end-3)-positions.begin();if(a==b)continue;
  vector<int>obs(b-a);for(int k=a;k<b;k++)obs[k-a]=hp_train[k].p+hp_train[k].n<=rd.end-3?hp_train[k].n:-10000;
  int x=rd.pos,q=0,k=a;
  for(auto c:rd.cigar){int n=c>>4,op=c&15;
   if(op==0||op==7||op==8){x+=n;q+=n;}
   else if(op==1){while(k<b&&hp_train[k].p+hp_train[k].n<x)k++;
    if(k<b&&hp_train[k].p<=x&&hp_train[k].p+hp_train[k].n>=x){bool good=true;for(int j=0;j<n;j++)if(rd.seq[q+j]!=hp_train[k].base){good=false;break;}if(good)obs[k-a]+=n;else obs[k-a]=-10000;}q+=n;
   }else if(op==2||op==3){while(k<b&&hp_train[k].p+hp_train[k].n<=x)k++;
    for(int j=k;j<b&&hp_train[j].p<x+n;j++){auto&h=hp_train[j];if(op==3||x<h.p||x+n>h.p+h.n)obs[j-a]=-10000;else obs[j-a]-=n;}x+=n;
   }else if(op==4)q+=n;
  }
  for(int j=a;j<b;j++){int d=obs[j-a]-hp_train[j].n;if(d>=-12&&d<=12){auto&cnt=hp_train[j].counts[d+12];if(cnt<65535)cnt++;}}
 }
 double sums[101][25]={},total[101]={};long sites=0;
 int votes[101][25]={},mode[101]={};
 for(auto&h:hp_train){double n=accumulate(h.counts.begin(),h.counts.end(),0.);if(n<5)continue;int best=max_element(h.counts.begin(),h.counts.end())-h.counts.begin();votes[h.n][best]++;}
 for(int l=0;l<=100;l++)mode[l]=max_element(votes[l],votes[l]+25)-votes[l];
 for(auto&h:hp_train){double n=accumulate(h.counts.begin(),h.counts.end(),0.);if(n<5||h.counts[12]<.20*n||(max_element(h.counts.begin(),h.counts.end())-h.counts.begin())!=mode[h.n])continue;sites++;double w=min(1.,50./n);for(int d=0;d<25;d++)sums[h.n][d]+=h.counts[d]*w;total[h.n]+=n*w;}
 double dr=0,ir=0,denom=0;
 for(int l=6;l<=50;l++)if(total[l]>=100){double mean=0,var=0;for(int d=0;d<25;d++){double prob=sums[l][d]/total[l];mean+=(d-12)*prob;var+=(d-12)*(d-12)*prob;}var-=mean*mean;dr+=total[l]*max(0.,(var-mean)*.5);ir+=total[l]*max(0.,(var+mean)*.5);denom+=total[l]*l;}
 if(denom>0){hp_del_rate=clamp(dr/denom,.002,.08);hp_ins_rate=clamp(ir/denom,.001,.06);}
 for(int l=0;l<=100;l++){
  double row[25]={},weight=0;
  double bw=.65+.022*l;
  for(int k=3;k<=70;k++)if(total[k]>0&&abs(k-l)<max(4.,bw*3)){
   double w=exp(-.5*(k-l)*(k-l)/(bw*bw))*total[k]/(total[k]+300.);weight+=w;
   for(int d=0;d<25;d++)row[d]+=w*sums[k][d]/total[k];
  }
  for(int o=0;o<=125;o++){
   int d=o-l;double prior=hp_poisson(l,o),emp=d>=-12&&d<=12?row[d+12]:0;
   hp_model[l][o]=max(1e-6,(emp+.12*prior)/(weight+.12));
  }
  double z=0;for(int o=0;o<=125;o++)z+=hp_model[l][o];for(int o=0;o<=125;o++)hp_model[l][o]/=z;
 }
 cerr<<"Calibrated ONT homopolymer lengths from "<<sites<<" reference runs; deletion rate="<<hp_del_rate<<", insertion rate="<<hp_ins_rate<<"\n";
 vector<HPRun>().swap(hp_train);
}
static double hp_probability(int length,int observed) {
 if(length>=0&&length<=100&&observed<=125)return hp_model[length][observed];
 return hp_poisson(length,observed);
}
static bool call_hp(int start,int len,char base,const vector<Variant>&candidates,const vector<int>&idx,Call&call) {
 vector<int>alleles={len};set<int>options;
 for(int l=max(0,len-5);l<=len+5;l++)if(l!=len)options.insert(l);
 for(auto&v:candidates){int l=len+(int)v.a.size()-(int)v.r.size();for(int d=-2;d<=2;d++)if(l+d>=0&&abs(l+d-len)<=100)options.insert(l+d);}
 for(int l:options)if(l!=len)alleles.push_back(l);
 int na=alleles.size();vector<vector<double>>ls;vector<int>strand,observed,mq;unordered_map<uint64_t,int>seen;
 for(int id:idx){auto&rd=reads[id];int obs=hp_observation(rd,start,len,base);if(obs<0)continue;
  auto it=seen.find(rd.id);if(it!=seen.end()){if(rd.mq<=mq[it->second])continue;int k=it->second;observed[k]=obs;strand[k]=!(rd.flag&16);mq[k]=rd.mq;}
  else{seen[rd.id]=observed.size();observed.push_back(obs);strand.push_back(!(rd.flag&16));mq.push_back(rd.mq);}
 }
 if(observed.size()<4)return false;
 for(int k=0;k<(int)observed.size();k++){vector<double>l;double me=qerr[min(mq[k],60)];for(int a:alleles){double prob=hp_probability(a,observed[k]);prob=(1-me)*prob+me/100.;l.push_back(log(max(1e-7,prob)));}ls.push_back(move(l));}
 double top=-1e100,second=-1e100,rr=-1e100;int ga=0,gb=0;
 for(int a=0;a<na;a++)for(int b=a;b<na;b++){
  double ll=a==0&&b==0?0:-gap_prior-(a&&b&&a!=b?2.:0.)-(a==b&&a?1.:0.);
  for(auto&l:ls)ll+=logadd(l[a],l[b])-.69314718056;
  if(a==0&&b==0)rr=ll;
  if(ll>top){second=top;top=ll;ga=a;gb=b;}else second=max(second,ll);
 }

 if(!ga&&!gb)return false;
 double qual=(top-rr)*4.34294482;if(qual<hp_qual)return false;
 int p=start-1,mindel=min({len,alleles[ga],alleles[gb]});
 // Pad the reference by the longest selected deletion, and trim afterwards.
 int removed=len-mindel;call.p=p;call.r=refseq.substr(p,removed+1);string anchor=refseq.substr(p,1);
 vector<int>selected={0};if(ga)selected.push_back(ga);if(gb&&gb!=ga)selected.push_back(gb);
 vector<int>ad(selected.size(),0),fw(selected.size(),0),rv(selected.size(),0);
 for(int k=0;k<(int)ls.size();k++){
  int best=0;for(int j=1;j<(int)selected.size();j++)if(ls[k][selected[j]]>ls[k][selected[best]])best=j;
  ad[best]++;if(strand[k])fw[best]++;else rv[best]++;
 }
 for(int j=1;j<(int)selected.size();j++)if(strand_bad(fw[j],rv[j],fw[0],rv[0]))return false;
 call.a.clear();int g1=0,g2=0;
 for(int j=1;j<(int)selected.size();j++){int target=alleles[selected[j]],n=removed+target-len;call.a.push_back(anchor+string(n,base));if(selected[j]==ga)g1=j;if(selected[j]==gb)g2=j;}
 call.g1=g1;call.g2=g2;call.dp=observed.size();call.ad=ad;call.qual=qual;call.gq=(top-second)*4.34294482;
 return true;
}

struct Event {Variant v;Evidence e;bool snp=false;};
static vector<Call> haplotype_cluster(vector<Event> ev,const vector<int>&idx) {
 vector<Call>out;if(ev.empty())return out;
 // Keep the strongest hypotheses when noisy long reads generate many alternatives.
 if(ev.size()>14){stable_sort(ev.begin(),ev.end(),[](const Event&a,const Event&b){return a.e.n>b.e.n;});ev.resize(14);}
 sort(ev.begin(),ev.end(),[](const Event&a,const Event&b){return a.v<b.v;});
 int ne=ev.size(),p=ev.front().v.p,end=p+1,rend=p+1;
 auto event_cost=[&](int k){const auto&v=ev[k].v;return (v.r.size()==1&&v.a.size()==1)||(min(v.r.size(),v.a.size())==1&&v.r[0]==v.a[0])?1:2;};
 auto mask_cost=[&](uint64_t mask){int cost=0;for(int k=0;k<ne;k++)if(mask>>k&1)cost+=event_cost(k);return cost;};
 auto description_cost=[&](uint64_t mask){int cost=0;for(int k=0;k<ne;k++)if(mask>>k&1)cost+=10*event_cost(k)+(event_cost(k)>1);return cost;};
 for(auto&e:ev){end=max(end,e.v.p+(int)e.v.r.size());rend=max(rend,repeat_right(e.v));}
 if(rend-p>600)return out;
 vector<uint64_t> masks={0};
 auto compatible=[&](uint64_t mask,int k){for(int j=0;j<ne;j++)if(mask>>j&1){auto&a=ev[j].v;auto&b=ev[k].v;if(a.p<(int)(b.p+b.r.size())&&b.p<(int)(a.p+a.r.size()))return false;}return true;};
 if(ne<=7){for(int k=0;k<ne;k++){int nn=masks.size();for(int j=0;j<nn;j++)if(compatible(masks[j],k))masks.push_back(masks[j]|(1ULL<<k));}}
 else{
  unordered_set<uint64_t> seen;seen.insert(0);
  auto add=[&](uint64_t m){if(masks.size()<128&&seen.insert(m).second)masks.push_back(m);};
  for(int k=0;k<ne;k++)add(1ULL<<k);
  unordered_map<int,uint64_t> rm;
  for(int k=0;k<ne;k++)for(int id:ev[k].e.ids)if(compatible(rm[id],k))rm[id]|=1ULL<<k;
  vector<pair<int,uint64_t>>obs;map<uint64_t,int>cnt;for(auto&a:rm)cnt[a.second]++;for(auto&a:cnt)obs.emplace_back(-a.second,a.first);sort(obs.begin(),obs.end());for(auto&a:obs)add(a.second);
  for(int k=0;k<ne;k++)for(int j=k+1;j<ne;j++)if(compatible(1ULL<<k,j))add((1ULL<<k)|(1ULL<<j));
 }
 // Collapse sequence-identical hypotheses; favor parsimonious variant descriptions.
 int wl=max(0,p-25),wr=min((int)refseq.size(),rend+25);string region=refseq.substr(wl,wr-wl);
 map<string,int>uni;vector<uint64_t>hm;
 for(auto mask:masks){string hap=region;for(int k=ne-1;k>=0;k--)if(mask>>k&1)hap.replace(ev[k].v.p-wl,ev[k].v.r.size(),ev[k].v.a);
  auto it=uni.find(hap);if(it==uni.end()){uni[hap]=hm.size();hm.push_back(mask);}else if(description_cost(mask)<description_cost(hm[it->second]))hm[it->second]=mask;
 }
 int nh=hm.size();if(nh<2)return out;
 vector<vector<double>>ls;vector<int>strands,qualities;unordered_map<uint64_t,int>named;vector<uint64_t>spans;
 for(int id:idx){const Read&rd=reads[id];if(rd.pos>end+5||rd.end<p-5)continue;
  Segment z;if(!extract_segment(rd,wl,wr,z)||z.q1-z.q0>1100)continue;
  uint64_t covered=0,apply=0;
  for(int k=0;k<ne;k++){auto&v=ev[k].v;if(v.p>=z.l&&v.p+(int)v.r.size()<=z.r)apply|=1ULL<<k;
   if(v.p>=max(z.l+3,rd.pos+(platform?15:3))&&v.p+(int)v.r.size()<=min(z.r-3,rd.end-(platform?15:3))&&(ev[k].snp||repeat_right(v)<=z.r-3))covered|=1ULL<<k;
  }
  for(int k=0;k<ne;k++)if(ev[k].snp&&(covered>>k&1))for(int j=0;j<ne;j++)if(!ev[j].snp){auto&v=ev[j].v;if(v.r.size()>v.a.size()&&ev[k].v.p>v.p&&ev[k].v.p<v.p+(int)v.r.size()&&!(covered>>j&1))covered&=~(1ULL<<k);}
  // A partial complex allele must not vote against its fully represented sub-allele.
  for(int pass=0;pass<2;pass++)for(int j=0;j<ne;j++)if(!(covered>>j&1)){
   const auto&v=ev[j].v;bool complex=v.r.size()!=v.a.size()&&(min(v.r.size(),v.a.size())>1||v.r[0]!=v.a[0]);
   if(complex)for(int k=0;k<ne;k++)if(ev[k].v.p<(int)(v.p+v.r.size())&&v.p<(int)(ev[k].v.p+ev[k].v.r.size()))covered&=~(1ULL<<k);
  }
  if(!covered)continue;
  apply=covered;
  string base=refseq.substr(z.l,z.r-z.l);vector<double>l(nh);unordered_map<string,double>cache;
  for(int a=0;a<nh;a++){string h=base;uint64_t mask=hm[a]&apply;for(int k=ne-1;k>=0;k--)if(mask>>k&1)h.replace(ev[k].v.p-z.l,ev[k].v.r.size(),ev[k].v.a);
   auto it=cache.find(h);if(it==cache.end()){double val=align_score(rd,z,h);cache.emplace(h,val);l[a]=val;}else l[a]=it->second;
  }
  double mx=*max_element(l.begin(),l.end());double er=platform==2?.02:platform==1?.002:.0008;
  double mq=rd.mq;if(platform==0&&!(rd.flag&2))mq=min(mq,15.);
  er=max(er,pow(10.,-mq/10.));er=min(.65,er);
  if(platform==0&&mx<-(12+.12*(z.q1-z.q0)))er=max(er,.12);
  for(double&v:l)v=log((1-er)*exp(max(-60.,v-mx))+er);
  auto it=named.find(rd.id);
  if(it!=named.end()){
   int k=it->second;double old=*min_element(ls[k].begin(),ls[k].end()),neu=*min_element(l.begin(),l.end());
   if(rd.mq>qualities[k]||(rd.mq==qualities[k]&&neu<old)){ls[k]=move(l);strands[k]=!(rd.flag&16);qualities[k]=rd.mq;spans[k]=covered;}
  }else{named[rd.id]=ls.size();ls.push_back(move(l));strands.push_back(!(rd.flag&16));qualities.push_back(rd.mq);spans.push_back(covered);}
  if(ls.size()>=200)break;
 }
 if((int)ls.size()<minimum_depth)return out;
 struct GT {int a,b;double ll;};vector<GT>gts;double top=-1e100;int ga=0,gb=0;
 for(int a=0;a<nh;a++)for(int b=a;b<nh;b++){
  uint64_t vars=hm[a]|hm[b],hom=hm[a]&hm[b];int nv=mask_cost(vars);
  double ll=nv?(-gap_prior-3.0*(nv-1)-1.0*mask_cost(hom)):0;
  for(auto&l:ls)ll+=logadd(l[a],l[b])-.69314718056;
  gts.push_back({a,b,ll});if(ll>top){top=ll;ga=a;gb=b;}
 }
 uint64_t selected=hm[ga]|hm[gb];if(!selected)return out;
 vector<int>dose(ne),ad(ne),rf(ne),af(ne),rr(ne),ar(ne),dp(ne);vector<double>qual(ne),gq(ne);
 for(int k=0;k<ne;k++)if(selected>>k&1){
  dose[k]=((hm[ga]>>k)&1)+((hm[gb]>>k)&1);double alt0=-1e100,other=-1e100;
  for(auto&g:gts){int d=((hm[g.a]>>k)&1)+((hm[g.b]>>k)&1);if(!d)alt0=max(alt0,g.ll);if(d!=dose[k])other=max(other,g.ll);}
  qual[k]=(top-alt0)*4.34294482;gq[k]=(top-other)*4.34294482;
  for(int i=0;i<(int)ls.size();i++)if(spans[i]>>k&1){dp[k]++;double yes=-1e100,no=-1e100;for(int a=0;a<nh;a++)if(hm[a]>>k&1)yes=max(yes,ls[i][a]);else no=max(no,ls[i][a]);if(yes-no>1){ad[k]++;if(strands[i])af[k]++;else ar[k]++;}else if(no-yes>1){if(strands[i])rf[k]++;else rr[k]++;}}
  if(qual[k]<gap_qual||ad[k]<2||strand_bad(af[k],ar[k],rf[k],rr[k])){dose[k]=0;selected&=~(1ULL<<k);}
 }
 if(!selected)return out;
 // Combine overlapping alternatives into valid multiallelic records.
 for(int k=0;k<ne;){if(!dose[k]){k++;continue;}int j=k+1,qend=ev[k].v.p+ev[k].v.r.size();vector<int>which={k};
  while(j<ne&&ev[j].v.p<qend){if(dose[j]){which.push_back(j);qend=max(qend,ev[j].v.p+(int)ev[j].v.r.size());}j++;}
  int start=ev[k].v.p;string r=refseq.substr(start,qend-start),h1=r,h2=r;double qu=999,gqual=999;int depth=0;
  for(int t=(int)which.size()-1;t>=0;t--){int x=which[t];auto&v=ev[x].v;if(hm[ga]>>x&1)h1.replace(v.p-start,v.r.size(),v.a);if(hm[gb]>>x&1)h2.replace(v.p-start,v.r.size(),v.a);qu=min(qu,qual[x]);gqual=min(gqual,gq[x]);depth=max(depth,dp[x]);}
  Call c;c.p=start;c.r=r;c.qual=qu;c.gq=gqual;c.dp=depth;vector<string>alleles={r};
  auto ai=[&](const string&a){for(int x=0;x<(int)alleles.size();x++)if(alleles[x]==a)return x;alleles.push_back(a);return (int)alleles.size()-1;};
  c.g1=ai(h1);c.g2=ai(h2);
  if(platform>0&&which.size()==1&&alleles.size()==2&&!ev[which[0]].snp){
   int event=which[0];auto&v=ev[event].v;unordered_set<uint64_t>rawalt,allmol;for(int id:ev[event].e.ids)rawalt.insert(reads[id].id);int ac=0,nc=0;
   for(int id:idx){auto&rd=reads[id];if(rd.mq<5||rd.pos>v.p-3||rd.end<repeat_right(v)+3)continue;if(!allmol.insert(rd.id).second)continue;
    if(rawalt.count(rd.id)){nc++;ac++;continue;}
    bool gap=false;int x=rd.pos;for(auto cg:rd.cigar){int n=cg>>4,op=cg&15;if(op==0||op==7||op==8)x+=n;else if(op==1){if(x>=v.p&&x<=repeat_right(v)+1)gap=true;}else if(op==2||op==3){if(x<=repeat_right(v)+1&&x+n>=v.p)gap=true;x+=n;}if(x>repeat_right(v)+1)break;}if(!gap)nc++;
   }
   double er=platform==2?(abs((int)v.r.size()-(int)v.a.size())>=3?.02:.05):.005;
   double lh=nc*log(.5),la=ac*log(1-er)+(nc-ac)*log(er)-1,rgq=abs(lh-la)*4.34294482;
   if(nc>=6&&rgq>=15&&ac>=3){bool homo=la>lh;
    if((homo&&ac>=nc*.9)||(!homo&&abs((int)v.r.size()-(int)v.a.size())>=3&&ac>=nc*.2&&ac<=nc*.8)){c.g1=homo?1:0;c.g2=1;c.gq=rgq;}
   }
  }
  for(int t=1;t<(int)alleles.size();t++)c.a.push_back(alleles[t]);
  c.ad={max(0,depth-ad[which[0]]),ad[which[0]]};
  if(alleles.size()==3){
   for(int x:which)if(((hm[ga]^hm[gb])>>x)&1){int yes=ad[x],no=rf[x]+rr[x];c.ad={0,((hm[ga]>>x)&1)?yes:no,((hm[gb]>>x)&1)?yes:no};break;}
  }
  // Trim shared padding without disturbing multiple alternative representations.
  bool more=true;while(more&&c.r.size()>1){more=true;char z=c.r.back();for(auto&a:c.a)if(a.size()<2||a.back()!=z)more=false;if(more){c.r.pop_back();for(auto&a:c.a)a.pop_back();}}
  more=true;while(more&&c.r.size()>1){more=true;char z=c.r[0];for(auto&a:c.a)if(a.size()<2||a[0]!=z)more=false;if(more){c.r.erase(0,1);for(auto&a:c.a)a.erase(0,1);c.p++;}}
  if(!c.a.empty()&&(c.g1||c.g2))out.push_back(move(c));
  k=j;
 }
 return out;
}

struct Obs {uint64_t id;int b,q,mq,f;};
static vector<Call> call_snps(int lo,int hi,int left,const vector<Pile>&pile,const vector<int>&idx) {
 vector<int>pos;vector<vector<Obs>>ob;
 for(int p=lo;p<hi;p++){auto&t=pile[p-left];int rb=bcode(refseq[p]);if(rb>3)continue;int dp=0,mx=0;for(int b=0;b<4;b++){dp+=t.n[b];if(b!=rb)mx=max(mx,t.n[b]);}if(mx>=2&&mx>=dp*(platform==2?.10:.06)){pos.push_back(p);ob.emplace_back();}}
 if(pos.empty())return {};
 for(int id:idx){const Read&r=reads[id];if(r.end<pos.front()||r.pos>pos.back())continue;int qs0=0,qs1=r.seq.size();
  for(auto c:r.cigar){if((c&15)==4)qs0+=c>>4;else if((c&15)!=5)break;}
  for(auto it=r.cigar.rbegin();it!=r.cigar.rend();it++){if((*it&15)==4)qs1-=*it>>4;else if((*it&15)!=5)break;}
  int triml=platform==0?max(3,min(20,qs0/2+3)):15,trimr=platform==0?max(3,min(20,((int)r.seq.size()-qs1)/2+3)):15;
  int mq=r.mq;
  if(platform==0){if(!(r.flag&2))mq=min(mq,mq<30?10:20);if(qs0+(int)r.seq.size()-qs1>25)mq=min(mq,20);}
  int x=r.pos,q=0;for(auto c:r.cigar){int n=c>>4,op=c&15;
   if(op==0||op==7||op==8){auto it=lower_bound(pos.begin(),pos.end(),x);while(it!=pos.end()&&*it<x+n){int k=q+*it-x;if(k>=qs0+triml&&k<qs1-trimr){int b=bcode(r.seq[k]),qual=(unsigned char)r.qual[k];if(b<4&&qual>=(platform==0?13:10))ob[it-pos.begin()].push_back({r.id,b,qual,mq,!(r.flag&16)});}it++;}x+=n;q+=n;
   }else if(op==1||op==4)q+=n;else if(op==2||op==3)x+=n;
  }
 }
 vector<Call>out;
 for(int i=0;i<(int)pos.size();i++){
  unordered_map<uint64_t,int>seen;vector<Obs>obs;for(auto&o:ob[i]){auto it=seen.find(o.id);if(it==seen.end()){seen[o.id]=obs.size();obs.push_back(o);}else{auto&old=obs[it->second];if(min(o.mq,o.q)>min(old.mq,old.q))old=o;}}
  int dp=obs.size(),rb=bcode(refseq[pos[i]]);int count[4]={0},fw[4]={0};for(auto&o:obs){count[o.b]++;fw[o.b]+=o.f;}
  vector<int>als={rb};for(int b=0;b<4;b++)if(b!=rb&&count[b]>=2&&count[b]>=dp*.06)als.push_back(b);if(als.size()==1||dp<minimum_depth)continue;
  double top=-1e100,second=-1e100,rr=-1e100;int ga=0,gb=0;
  for(int a=0;a<(int)als.size();a++)for(int b=a;b<(int)als.size();b++){
   double ll=(a==0&&b==0)?0:(a==b?-snp_prior-.7:-snp_prior);
   for(auto&o:obs){double er=max(platform==2?.015:platform==1?.002:.0015,qerr[min(o.q,35)]);double me=qerr[min(o.mq,60)];
    // Homozygous alternate calls allow a small tail of mismapped reference reads.
    if(a==b&&a!=0)er=max(er,platform==2?.04:.025);
    double pa=o.b==als[a]?1-er:er/3,pb=o.b==als[b]?1-er:er/3;
    ll+=log((1-me)*(pa+pb)*.5+me*.25);
   }
   if(a==0&&b==0)rr=ll;
   if(ll>top){second=top;top=ll;ga=a;gb=b;}else second=max(second,ll);
  }
  if(!ga&&!gb)continue;
  double qual=(top-rr)*4.34294482;if(qual<snp_qual+min(5.,max(0.,(dp-15)*.5)))continue;
  bool bad=false;for(int g:{ga,gb})if(g&&strand_bad(fw[als[g]],count[als[g]]-fw[als[g]],fw[rb],count[rb]-fw[rb]))bad=true;if(bad)continue;
  Call c;c.p=pos[i];c.r=string(1,refseq[c.p]);c.g1=ga;c.g2=gb;c.dp=dp;c.qual=qual;c.gq=(top-second)*4.34294482;c.ad={count[rb]};for(int a=1;a<(int)als.size();a++){c.a.push_back(string(1,bases[als[a]]));c.ad.push_back(count[als[a]]);}out.push_back(move(c));
 }
 return out;
}

static vector<Call> process_tile(int lo,int hi,const vector<int>&idx) {
 int left=max(0,lo-2100),right=min((int)refseq.size(),hi+2100);
 vector<Pile> pile(right-left);
 map<Variant,Evidence> indels;
 struct Edit {int p,end,q0,q1;bool gap;};
 for(int id:idx){const Read&r=reads[id];int x=r.pos,q=0;int trim=platform==0?3:15;
  vector<Edit>edits;bool assemble=platform==0&&r.mq>=10;
  int qs0=0,qs1=r.seq.size();
  for(auto c:r.cigar){if((c&15)==4)qs0+=c>>4;else if((c&15)!=5)break;}
  for(auto it=r.cigar.rbegin();it!=r.cigar.rend();it++){if((*it&15)==4)qs1-=*it>>4;else if((*it&15)!=5)break;}
  for(uint32_t c:r.cigar){int n=c>>4,op=c&15;
   if(op==0||op==7||op==8){int a=max(0,left-x),z=min(n,right-x);for(int j=a;j<z;j++){int k=q+j;if(k<qs0+trim||k>=qs1-trim)continue;int b=bcode(r.seq[k]),qual=(unsigned char)r.qual[k];if(b>3||qual<(platform==0?13:10))continue;Pile&t=pile[x+j-left];t.n[b]++;
     if(assemble&&qual>=20&&r.seq[k]!=refseq[x+j])edits.push_back({x+j,x+j+1,k,k+1,false});}
    x+=n;q+=n;
   } else if(op==1||op==2){if(n<=100&&x>0&&q>=qs0+trim&&q<qs1-trim){Variant v;v.p=x-1;v.r=refseq.substr(v.p,op==2?n+1:1);v.a=op==1?refseq.substr(v.p,1)+r.seq.substr(q,n):refseq.substr(v.p,1);
    if(assemble)edits.push_back({x-1,x+(op==2?n:0),q-1,q+(op==1?n:0),true});
    normalize(v);
    if(v.p>=lo-200&&v.p<hi+200&&v.a.find_first_not_of("ACGT")==string::npos){auto&e=indels[v];if(e.ids.empty()||e.ids.back()!=id){e.n++;e.ids.push_back(id);}}}
    if(op==1)q+=n;else{for(int j=max(0,left-x);j<min(n,right-x);j++)pile[x+j-left].del++;x+=n;}
   }else if(op==3)x+=n;else if(op==4)q+=n;
  }
  if(assemble)for(int a=0;a<(int)edits.size();){int b=a+1,end=edits[a].end,q0=edits[a].q0,q1=edits[a].q1;bool gap=edits[a].gap;
   while(b<(int)edits.size()&&edits[b].p<=end+6&&edits[b].end-edits[a].p<=120){end=max(end,edits[b].end);q0=min(q0,edits[b].q0);q1=max(q1,edits[b].q1);gap|=edits[b].gap;b++;}
   if(b-a>=2&&gap&&q0>=0&&q1>q0&&q1-q0<=200&&abs((end-edits[a].p)-(q1-q0))<=100&&end-edits[a].p!=q1-q0){
    Variant v{edits[a].p,refseq.substr(edits[a].p,end-edits[a].p),r.seq.substr(q0,q1-q0)};normalize(v);
    if(v.p>=lo-200&&v.p<hi+200&&v.r.find_first_not_of("ACGT")==string::npos&&v.a.find_first_not_of("ACGT")==string::npos){auto&e=indels[v];if(e.ids.empty()||e.ids.back()!=id){e.n++;e.ids.push_back(id);}}
   }
   a=b;
  }
 }
 vector<Call>out=call_snps(max(left,lo-200),min(right,hi+200),left,pile,idx);

 vector<Event>events;
 map<int,vector<Variant>> hp_candidates;
 for(auto&c:out)for(int k=0;k<(int)c.a.size();k++){
  if(c.a[k].size()!=1||c.r.size()!=1)continue;
  if(c.ad[k+1]<2)continue;
  Event e;e.v={c.p,c.r,c.a[k]};e.snp=true;e.e.n=c.ad[k+1];events.push_back(move(e));
 }
 for(auto&it:indels){const Variant&v=it.first;const Evidence&e=it.second;Pile&t=pile[v.p-left];int dp=t.del;for(int b=0;b<4;b++)dp+=t.n[b];
  bool near=false;if(e.n==1){int ns=0;for(auto&c:out)if(abs(c.p-v.p)<35)ns++;near=ns>=2||(platform==0&&dp<=15);}
  if(e.n<(near?1:2)||e.n<dp*(near?.015:platform==2?.08:.035))continue;
  int st,hl,delta;char hb;
  if(platform==2&&hp_variant(v,st,hl,hb,delta)){hp_candidates[st].push_back(v);continue;}
  Event event;event.v=v;event.e=e;events.push_back(move(event));
 }
 sort(events.begin(),events.end(),[](const Event&a,const Event&b){return a.v<b.v;});
 vector<Call>ret;set<int>replaced;
 for(auto&entry:hp_candidates){int st,hl,delta;char hb;hp_variant(entry.second[0],st,hl,hb,delta);Call c;if(call_hp(st,hl,hb,entry.second,idx,c))ret.push_back(move(c));}
 for(int i=0;i<(int)events.size();){int j=i+1,eend=events[i].v.p+events[i].v.r.size();bool gap=!events[i].snp;
  while(j<(int)events.size()&&events[j].v.p<=eend+35&&events[j].v.p-events[i].v.p<160){eend=max(eend,events[j].v.p+(int)events[j].v.r.size());gap|=!events[j].snp;j++;}
  if(gap){vector<Event>cluster(events.begin()+i,events.begin()+j);auto calls=haplotype_cluster(cluster,idx);for(int k=i;k<j;k++)if(events[k].snp){
    bool retain=false;if(platform>0)for(auto&old:out)if(old.p==events[k].v.p&&old.qual>=35&&old.gq>=15){
      retain=true;for(auto&cc:calls)if(cc.r.size()!=1||cc.a[0].size()!=1){Variant v{cc.p,cc.r,cc.a[0]};if(old.p>=v.p-2&&old.p<repeat_right(v)+3)retain=false;}
    }
    if(!retain)replaced.insert(events[k].v.p);
   }for(auto&c:calls){
    if(c.r.size()==1&&c.a.size()==1&&c.a[0].size()==1&&!replaced.count(c.p))continue;
    if(c.r.size()==1&&c.a.size()==1&&c.a[0].size()==1){
     bool overlap=false;for(auto&e:cluster)if(!e.snp&&e.v.r.size()>e.v.a.size()&&c.p>e.v.p&&c.p<e.v.p+(int)e.v.r.size())overlap=true;
     if(!overlap)for(auto&old:out)if(old.p==c.p&&old.r==c.r&&old.a==c.a&&((old.g1==1&&old.g2==1&&old.dp>=10&&old.ad[1]>=.95*old.dp&&old.gq>=20)||(platform>0&&old.gq>=15))){c.g1=old.g1;c.g2=old.g2;c.gq=old.gq;}
    }
    ret.push_back(move(c));
   }}
  i=j;
 }
 for(auto&c:out)if(!replaced.count(c.p))ret.push_back(move(c));
 out.clear();for(auto&c:ret)if(c.p>=lo&&c.p<hi)out.push_back(move(c));

 return out;
}
int main(int argc,char**argv){try{
 if(argc!=4){cerr<<"caller ref.fa output.vcf threads < raw.bam\n";return 2;}
 ifstream rf(argv[1]);if(!rf)throw runtime_error("Cannot open FASTA");string line;bool in=false;while(getline(rf,line)){if(line.empty())continue;if(line[0]=='>'){if(in)break;in=line.substr(1,5)=="chr20"&&(line.size()==6||isspace(line[6]));}else if(in){for(char c:line)if(!isspace(c))refseq+=toupper(c);}}if(refseq.empty())throw runtime_error("No chr20 FASTA");
 for(int q=0;q<256;q++)qerr[q]=pow(10.,-q/10.);
 int threads=max(1,atoi(argv[3]));omp_set_num_threads(threads);
 setvbuf(stdin,nullptr,_IOFBF,4*1024*1024);read_bam();rescue_clips();learn_hp_model();
 int nt=(refseq.size()+TILE-1)/TILE;vector<vector<int>>bins(nt);
 for(int i=0;i<(int)reads.size();i++){int a=max(0,(reads[i].pos-2100)/TILE),b=min(nt-1,(reads[i].end+2100)/TILE);for(int t=a;t<=b;t++)bins[t].push_back(i);}
 vector<vector<Call>>res(nt);
 #pragma omp parallel for schedule(dynamic,1)
 for(int t=0;t<nt;t++)if(!bins[t].empty())res[t]=process_tile(t*TILE,min((int)refseq.size(),(t+1)*TILE),bins[t]);
 vector<Call> all;for(auto&v:res)for(auto&c:v)all.push_back(move(c));sort(all.begin(),all.end(),[](const Call&a,const Call&b){return tie(a.p,a.r)<tie(b.p,b.r);});
 ofstream out(argv[2]);if(!out)throw runtime_error("Cannot write output VCF");
 out<<"##fileformat=VCFv4.2\n##source=OwnGermlineCaller\n##contig=<ID=chr20,length="<<refseq.size()<<">\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Diploid genotype\">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Genotype quality\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
 for(auto&c:all){out<<"chr20\t"<<c.p+1<<"\t.\t"<<c.r<<"\t";for(int i=0;i<(int)c.a.size();i++)out<<(i?",":"")<<c.a[i];out<<"\t"<<min(999.,c.qual)<<"\tPASS\t.\tGT:GQ:DP:AD\t"<<c.g1<<"/"<<c.g2<<":"<<(int)min(99.,c.gq)<<":"<<c.dp<<":";for(int i=0;i<(int)c.ad.size();i++)out<<(i?",":"")<<c.ad[i];out<<"\n";}
 if(all.empty())out<<"chr20\t1\t.\t"<<refseq[0]<<"\t.\t0\t.\t.\tGT\t0/0\n";
 cerr<<"Wrote "<<all.size()<<" variant records\n";
 return 0;
 }catch(exception&e){cerr<<"Error: "<<e.what()<<"\n";return 1;}}
