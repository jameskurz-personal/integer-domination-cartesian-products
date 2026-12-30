// Self-contained checker for the 223/250 certificate. C++20, -fopenmp -ftrapv.
// JSON subset: only arrays, objects and unescaped strings of letters, digits and '/'.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <omp.h>
using namespace std;
#ifdef NDEBUG
#error assertions must be active
#endif
using I = long long;
using Big = __int128_t;
string decimal(Big n){if(n<0)return "-"+decimal(-n);return (n<10?"":decimal(n/10))+char(48+n%10);}
struct Json{
 string v; vector<Json> a; map<string,Json> o;
 Json& operator[](string k){return o.at(k);}
 Json& operator[](int i){return a.at(i);}
 static string token(istream& f){
   char c; f>>c;assert(c=='"');string t;while(f.get(c)&&c!='"'){assert(isalnum(c)||c=='/');t+=c;}assert(f&&t.size());return t;
 }
 Json(istream& f){
   f>>ws; int c=f.peek();
   if(c=='"'){v=token(f);return;}
   assert(c=='['||c=='{'); f.get(); int end=c=='['?']':'}';
   f>>ws;if(f.peek()!=end)for(;;){
     if(c=='[')a.emplace_back(f);else{
       string k=token(f);f>>ws;assert(f.get()==':');assert(o.emplace(k,Json(f)).second);
     }
     f>>ws; if(f.peek()==end)break;assert(f.get()==',');
   }
   assert(f.get()==end);
 }
};
constexpr Big targetNum=892020,million=1000000;
constexpr I Q=1LL<<24;
constexpr Big Q2=Big(Q)*Q,Q3=Q2*Q,Q4=Q3*Q;
I dy(Json& j){
 string s=j.v;size_t d=s.find('/');
 auto parse=[](string t){assert(!t.empty()&&t.size()<10);I z=0;for(char c:t){assert(isdigit(c));z=z*10+c-'0';}return z;};
 I a=parse(s.substr(0,d)),b=d==string::npos?1:parse(s.substr(d+1));
 assert(b>0&&Q%b==0&&a<=4*b);return a*(Q/b);
}
// Interval endpoints measured in 2^-36. Products are widened before rounding.
// GCC C++20 signed right shift is floor division for both signs.
constexpr int shift=36;
constexpr I U=1LL<<shift;
I fp(I q){return q*(U/Q);}
I down(Big z){Big v=z>>shift; assert(v>-(Big(1)<<60)&&v<(Big(1)<<60));return I(v);}
I up(Big z){return -down(-z);}
I ceilrat(Big a,Big b){assert(a>=0&&b>0);Big v=(a+b-1)/b; assert(v<(Big(1)<<60));return I(v);}
struct R{
 I l,h;
 R(I t=0):l(t),h(t){}
 R(I a,I b):l(a),h(b){assert(a<=b);}
 I mid() const{return (l+h)>>1;}
 I width() const{return h-l;}
 R inv()const{assert(l>0);return {I(Big(U)*U/h),ceilrat(Big(U)*U,l)};}
 R pos()const{return {max(0LL,l),max(0LL,h)};}
 R hull0()const{return {min(l,0LL),max(h,0LL)};}
};
R operator+(R a,R b){return {a.l+b.l,a.h+b.h};}
R operator-(R a,R b){return {a.l-b.h,a.h-b.l};}
R operator-(R a){return {-a.h,-a.l};}
R operator*(R a,R b){
 Big s=Big(a.l)*b.l,t=Big(a.h)*b.h;
 if(a.l>=0&&b.l>=0)return {down(s),up(t)};
 Big v=Big(a.h)*b.l,w=Big(a.l)*b.h;
 return {down(min({s,t,v,w})),up(max({s,t,v,w}))};
}
R mulint(I n,R v){return n<0?R(n*v.h,n*v.l):R(n*v.l,n*v.h);}
const R one(U),half(U/2);
// e^-z via a tight table every 1/256, plus alternating sums for the remainder.
// Generating table with direct small-step product. No libm.
R tab[4097];
R smallExp(I z){
 assert(z>=0&&z<=U/256);
 R x(z),xx=x*x;
 // after the quadratic term the error is between -z^3/6 and 0
 R q=one-x+half*xx;
 return {q.l-ceilrat((x*xx).h,6),q.h};
}
R epoint(I z){assert(z>=0&&z<=16*U);return tab[z/(U/256)]*smallExp(z%(U/256));}
R expNeg(R z){return {epoint(z.h).l,epoint(z.l).h};}
// moments integral_0^1 t^i exp(-zt)dt. Alternating bounds through terms 15 and 16.
// For z>=1/4 use the exact antiderivatives instead.
R coef[2][17];
R moment(I z,int i){
 assert(0<=z&&z<=2*U);
 if(z>=U/4){
   R e=epoint(z),r=R(z).inv();return i?(one-(one+R(z))*e)*r*r:(one-e)*r;
 }
 R r(0);
 for(int k=16;k>=0;--k)r=coef[i][k]-R(z)*r;
 return r;
}
R moments(R z,int i){return {moment(z.h,i).l,moment(z.l,i).h};}
void tables(){
 tab[0]=one;
 // degree 5 + one ulp at step size
 R x(U/256),v=one;
 for(int k=5;k>0;k--)v=one-x*R(U/k,ceilrat(U,k))*v;
 R step(v.l,v.h+1); // (1/256)^6/720 < 2^-36
 for(int i=1;i<=4096;i++)tab[i]=tab[i-1]*step;
 Big f=1;
 for(int k=0;k<=16;k++){
   if(k)f*=k;
   for(int i=0;i<=1;i++){
     Big den=f*(k+i+1);coef[i][k]=R(k==16?0:I(U/den),ceilrat(U,den));
   }
 }
}
struct Line{I a,z;}; // phi(s) upper choice a*s+z
struct Price{I j,lambda,w; bool old; vector<Line> lines;};
struct Direction {
 I p,alpha,beta,rebate;
 I intercept[5];
 vector<Price> price;
};
struct Tile {I x,X,y,Y; Direction d[2];};
int capped=0,high893=0,corner893=0,scaled893=0,can893=0;
Big minCorner=Q4,minGap=Q3,minCell=Q3,maxErr=-Q3;
int worst=-1; I maxp=0; int terms=0,emptyDirs=0;
void setup(Direction &t,I p,I q){
 // p,q on Q grid. Intercepts rounded downward on U grid.
 t.p=fp(p); maxp=max(maxp,p);assert(1000*p<892*Q&&1000*q<892*Q);
 t.intercept[0]=0;t.intercept[1]=U;t.intercept[2]=2*U-fp(p);
 Big a=2*Q-q;
 t.intercept[3]=3*U-ceilrat((targetNum*Q2+million*Big(3*Q-2*q)*p)*U,million*Q*a);
 t.intercept[4]=4*U-ceilrat((8*million*a*p+7*targetNum*Q2-4*million*Big(Q)*p)*U,3*million*Q*a);
}
void makeLines(Direction &t,Price &w){
 // Supporting lines by convex combinations of miss lines (including the zero floor).
 I target=w.j+(w.old?0:t.p);
 I best=100*U;
 for(int k=0;k<=4;k++){
   I j=t.intercept[k];
   if(j>=target)best=min(best,k*U);
   if(j<target){
     if(k)w.lines.push_back({k*U,target-j});
     for(int l=0;l<=4;l++)if(t.intercept[l]>target){
       Big num=Big(k)*(t.intercept[l]-target)+Big(l)*(target-j);
       best=min(best,ceilrat(num*U,t.intercept[l]-j));
     }
   }
 }
 assert(U<=best&&best<=4*U&&w.j>0&&target>=U);
 w.lines.push_back({best,0});
}
// In this block every coefficient is a multiple of Q^-3 and RHS of Q^-4.
Tile readTile(Json &record,int idx){
 assert(record.a.size()==2&&record[0].a.size()==4);
 Tile b{}; b.x=dy(record[0][0]);b.X=dy(record[0][1]);b.y=dy(record[0][2]);b.Y=dy(record[0][3]);
 assert(0<=b.x&&b.x<b.X&&b.X<=Q&&0<=b.y&&b.y<b.Y&&b.Y<=Q);
 auto &c=record[1];assert(c.o.size()==3&&c["abr"].a.size()==2&&c["w"].a.size()==2);
 Big cell[3][3]={},E[2]={},A[2]={},rhs[4]={};
 auto add=[&](auto func){int i=0;for(I x:{b.x,b.X})for(I y:{b.y,b.Y})rhs[i++]+=func(x,y);};
 for(auto &[name,mult]:c["mu"].o){
   Big u=dy(mult)*Q2;
   if(name=="c1"||name=="c5"){
     int h=name=="c1"?1:2;
     for(int i=0;i<3;i++)for(int j=0;j<3;j++)
       if(!i||!j)cell[i][j]+=u;else if(i+j==3||(i+j==2&&h==1))cell[i][j]+=u/2;
     for(int i:{0,1}){E[i]-=u;A[i]-=u;}
     add([&](I x,I y){return (u/Q)*((x+y)*Q-h*x*y);});
   }else if(name=="c2"){
     for(int i=0;i<3;i++)for(int j=0;j<3;j++)
       cell[i][j]+=!i&&!j?3*u:(!i||!j)?2*u:(4-i-j)*u/2;
     add([&](I x,I y){return (u/Q)*(2*(x+y)*Q-3*x*y);});
   }else if(name=="c3"){
     cell[1][2]+=u;cell[2][1]+=u;cell[2][2]+=2*u;
     add([&](I x,I y){return (u/Q)*(Q-x)*(Q-y);});
   }else if(name=="c4"){
     cell[0][0]+=u;cell[0][1]+=u;cell[1][0]+=u;
     add([&](I x,I y){return (u/Q)*2*x*y;});
   }else{
     assert(name.size()==2&&(name[1]=='0'||name[1]=='1')); int s=name[1]-'0';
     auto inc=[&](int i,int j,Big z){if(s)swap(i,j);cell[i][j]+=z;};
     switch(name[0]){
     case 'A':inc(2,0,u);A[s]-=u;break;
     case 'Z':inc(2,1,-u);E[s]+=4*u;add([&](I x,I y){return -(u/Q)*2*x*y;});break;
     case 'E':
       for(int i=0;i<3;i++)inc(i,0,u);
       inc(2,1,u/2);E[s]-=u;A[s]-=u;
       add([&](I x,I y){if(s)swap(x,y);return (u/Q)*y*(Q-x);});break;
     default:abort();
     }
   }
 }
 bool invalid=false;
 for(int s:{0,1}){
   I p=s?b.X:b.Y,q=s?b.Y:b.X;
   auto &d=b.d[s];setup(d,p,q);
   auto &v=c["abr"][s];assert(v.a.size()==3);
   I a=dy(v[0]),be=dy(v[1]),r=dy(v[2]);
   d.alpha=fp(a);d.beta=fp(be);d.rebate=fp(r);
   Big cost=0,gain=0,packed=0,tail=Big(2)*p*r;
   bool high=false;
   for(Json &z:c["w"][s].a){
     assert(z.a.size()==4);I j=dy(z[0]),l=dy(z[1]),h=dy(z[2]),w=dy(z[3]);
     assert((h==0||h==Q)&&l>0&&l<=Q&&j>=Q);
     I cap=*max_element(d.intercept,d.intercept+5)/(U/Q);
     if(j>cap){j=cap;capped++;}
     I jp=h?j:j-p; assert(jp>0);
     d.price.push_back({fp(jp),fp(l),fp(w),h==Q,{}});
     makeLines(d,d.price.back()); terms++;
     gain+=Big(w)*jp; cost+=w*(Q2+Big(jp)*l); packed+=w*Big(h);
     tail+=Big(w)*max(jp,2*Q);
     Big t=2*Q-q;
     if(j>2*Q-p && 1000*t*(3*Q-j)<893*Q2+1000*Big(3*Q-2*q)*p
       &&1000*t*(12*Q-3*j-8*p)<6251*Q2-4000*Big(p)*Q)high=true;
   }
   invalid|=high;high893+=high;
   if(d.price.empty())emptyDirs++;
   assert(packed==Big(a)*Q&&cost<=(be-r)*Q2);
   minGap=min(minGap,(be-r)*Q2-cost);
   assert(tail<=2*Big(be)*Q); // D>=2: ignore -rB except worst 2pr, cancel theta K, slope <=sum w
   auto inc=[&](int i,int j,Big z){if(s)swap(i,j);cell[i][j]+=z;};
   inc(1,0,packed*Q);inc(1,1,cost);inc(1,2,cost);
   inc(2,0,a*Q2);inc(2,1,(be-r)*Q2);inc(2,2,be*Q2);
   E[s]+=4*r*Q2;A[s]+=(be-a)*Q2;
   add([&](I x,I y){return gain*Q*(Q-(s?y:x));});
 }
 Big peak=0;
 for(auto &row:cell)for(Big z:row)peak=max(peak,z);
 minCell=min(minCell,Q3-peak);assert(peak<=Q3);
 maxErr=max({maxErr,E[0],E[1],A[0],A[1]});assert(maxErr<=0);
 Big g=*min_element(rhs,rhs+4); assert(million*g>=targetNum*Q4);
 if(g<minCorner){minCorner=g;worst=idx;}
 corner893+=(1000*g<893*Q4);scaled893+=(1000*g<893*peak*Q);
 can893+=!invalid&&1000*g>=893*peak*Q;
 return b;
}
// Grid proof, including the diagonal. Work with closed squares.
constexpr int N=1024;
static unsigned short cover[N][N];
void coverage(vector<Tile>&list){
 for(auto &t:list){
   for(I a:{t.x,t.X,t.y,t.Y})assert(a*N%Q==0);
   for(int x=t.x*N/Q;x<t.X*N/Q;x++)for(int y=t.y*N/Q;y<t.Y*N/Q;y++)cover[x][y]++;
 }
 int needed=0,extra=0,overlap=0,missing893=0;
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){
   I lhs=1000LL*(N-x)*(N-y);
   if(x<=y&&lhs*1000>2*(million-targetNum)*N*N){needed++;assert(cover[x][y]);}
   else extra+=cover[x][y]>0;
   overlap+=cover[x][y]>1;
   missing893+=x<=y&&lhs>214LL*N*N&&!cover[x][y];
 }
 cout<<"grid needed "<<needed<<" missing 0 extra "<<extra<<" overlaps "<<overlap<<" missing893 "<<missing893<<endl;
}
struct Cuboid{R K,D,b;};
struct Eval{R val,k,d,b;};
struct Choice{int full,part;Line use[12];};
struct Counts{I nodes=0,prune=0,leaves=0,deep=0;};
// Independent calculus bounds in coordinates K,D,b=B/D.
// Apply a single globally valid lower plane to each clip, and an upper
// correction branch per term. At a second point keep all choices fixed.
int plane(const Direction&t,I K,I D,I b,bool full){
 int ans=-1; Big top=0;
 for(int k=0;k<=4;k++){
   Big height=Big(t.intercept[k]-t.p-k*D+(full?(1-k)*K:0))*2*U+Big(b)*D;
   if(height>top)top=height,ans=k;
 }
 return ans;
}
Line choose(const Price&w,R K,R D,R b){
 // Minimize a midpoint estimate among branches valid on this whole box.
 I x=K.mid(),s=D.mid(),v=b.mid(),g=down(Big(U-v)*s);
 I h=g+(w.old?x:0);
 I best=10*U;Line line{-2,0}; // -2: charge phi without discount, -1: individual cover
 I delta=w.old?0:v/2;
 for(auto z:w.lines){
   if(!z.z&&z.a-delta<best)best=z.a-delta,line={-2,z.a};
   if(z.z&&D.l<U/32)continue;
   I a=z.a-(w.old?0:b.l/2);
   I m=w.j-z.z-up(Big(a)*D.h);
   if(m<0||m+down(Big(U-b.h)*D.l)<U/64)continue;
   I den=w.j-z.z-down(Big(z.a-delta)*s)+g;
   if(den<=0)continue;
   I value=z.a-delta+(z.z?I(Big(z.z)*U/s):0)-I(Big(U-v)*h/den);
   if(value<best)best=value,line=z;
 }
 if(D.l>=U/32){
   I value=I(Big(w.j-(w.old?x:0))*U/s)-(U-v);
   if(value<best)best=value,line={-1,0};
 }
 assert(best<10*U);return line;
}
template<bool point> Eval evaluate(const Direction &t,Cuboid box,Choice&ch){
 auto [K,D,b]=box; R u=one-b,g=u*D;
 if(!point){
   ch.full=plane(t,K.mid(),D.mid(),b.mid(),true);
   ch.part=plane(t,0,D.mid(),b.mid(),false);
 }
 R Y=D,yk=0,yd=one,yb=0;
 for(int i:{0,1}){
   int k=i?ch.part:ch.full;if(k<0)continue;
   R z=R(t.intercept[k]-t.p)-mulint(k,D)+half*b*D;
   if(!i)z=z+mulint(1-k,K);
   Y=Y+z.pos();
   if(!point&&z.h>0){
     R dk=i?R(0):R((1-k)*U),dd=half*b-R(k*U),db=half*D;
     yk=yk+(z.l<0?dk.hull0():dk);yd=yd+(z.l<0?dd.hull0():dd);yb=yb+(z.l<0?db.hull0():db);
   }
 }
 Eval out{R(t.rebate)*b-R(t.beta),0,0,t.rebate};
 int index=0;
 for(const auto&w:t.price){
   if(!point)ch.use[index]=choose(w,K,D,b);
   auto [a,z]=ch.use[index++];
   R H=g+(w.old?K:R(0)),J=w.j,L=w.lambda,W=w.w,theta=w.old?one:R(0),ell=w.old?R(0):half;
   R c,ck,cd,cb,rem=J-(w.old?K:R(0));
   if(a==-2){
     c=R(z)-ell*b;cb=-ell;
   }else if(a==-1){
     R inv=D.inv();c=rem*inv-u;
     if(!point){ck=-theta*inv;cd=-rem*inv*inv;cb=one;}
   }else{
     R slope=R(a)-ell*b, t0=J-R(z), slopeDen=u-slope;
     R den=t0+slopeDen*D;
     // u-slope <=0, den=m+g. Intersect two evaluations.
     R alt=t0-slope*D+g;
     den=R(max(alt.l,den.l),min(alt.h,den.h));assert(den.l>=U/64);
     R inv=den.inv(), zD=z?R(z)*D.inv():R(0);
     c=slope+zD-u*H*inv;
     if(!point){
       ck=-theta*u*inv;
       cd= -u*(u*t0-slopeDen*(w.old?K:R(0)))*inv*inv;
       if(z)cd=cd-zD*D.inv();
       cb= -ell+(H+g)*inv-(one-ell)*g*H*inv*inv;
     }
   }
   R e=expNeg(L*D),f=L*moments(L*D,0),ey=expNeg(L*Y);
   R corr=c.pos();
   out.val=out.val+W*(rem*f+u*e+corr*ey);
   if(!point){
     if(c.h<=0)ck=cd=cb=0;
     else if(c.l<0){ck=ck.hull0();cd=cd.hull0();cb=cb.hull0();}
     R lc=L*corr;
     out.k=out.k+W*((ck-lc*yk)*ey-theta*f);
     out.d=out.d+W*((cd-lc*yd)*ey-L*(rem*L*moments(L*D,1)+u*e));
     out.b=out.b+W*((cb-lc*yb)*ey-e);
   }
 }
 return out;
}
bool prove(const Direction&t,Cuboid box,Counts&cnt,int depth){
 if(Big(box.D.l)*box.b.l>2*Big(t.p)*U){cnt.prune++;return true;}
 cnt.nodes++;cnt.deep=max(cnt.deep,I(depth));
 if(depth>=96||cnt.nodes>2000000)return false;
 Choice choices;
 Eval v=evaluate<false>(t,box,choices);
 if(v.val.h<=0){cnt.leaves++;return true;}
 Cuboid pt; I err=0; Big best=-1;
 R *axis=nullptr;
 auto handle=[&](R &a,R grad,R &anchor){
   I x=grad.l>=0?a.h:(grad.h<=0?a.l:a.mid());
   anchor=R(x);
   I excess=max(0LL,(grad*R(a.l-x,a.h-x)).h);
   err+=excess;
   Big score=Big(a.width())*(grad.width()+U/512)+Big(4)*excess*U;
   if(a.width()>1&&score>best)best=score,axis=&a;
 };
 handle(box.K,v.k,pt.K);handle(box.D,v.d,pt.D);handle(box.b,v.b,pt.b);
 Eval center=evaluate<true>(t,pt,choices);
 if(center.val.h+err<=0){cnt.leaves++;return true;}
 if(!axis)return false;
 R save=*axis; I cut=axis->mid();
 axis->h=cut;if(!prove(t,box,cnt,depth+1))return false;
 axis->l=cut;axis->h=save.h;return prove(t,box,cnt,depth+1);
}
int main(int argc,char**argv){
 assert(argc==2||argc==3);
 ifstream f(argv[1]);Json doc(f);f>>ws; assert(f.eof());
 assert(doc.o.size()==2&&doc["c0"].v=="223/250"&&doc["boxes"].a.size()==4461);
 tables();vector<Tile> list;
 for(auto &r:doc["boxes"].a)list.push_back(readTile(r,list.size()));
 coverage(list);
 cout<<"tiles "<<list.size()<<" terms "<<terms<<" empty "<<emptyDirs<<" maxp/Q "<<maxp<<" min corner "<<decimal(minCorner)<<"/"<<decimal(Q4)<<" tile "<<worst<<"\n";
 cout<<"min surplus gap "<<decimal(minGap)<<" min cell slack "<<decimal(minCell)<<" max error coeff "<<decimal(maxErr)<<" (scale "<<decimal(Q3)<<")\n";
 cout<<"millionths "<<decimal(targetNum)<<" capped "<<capped<<endl;
 int n=argc==3?stoi(argv[2]):int(list.size());assert(n>=1&&n<=int(list.size()));
 I nodes=0,pruned=0,leaves=0,depth=0,largest=0;int fail=0;
 #pragma omp parallel for schedule(dynamic,1) num_threads(12) reduction(+:nodes,pruned,leaves,fail) reduction(max:depth,largest)
 for(int i=0;i<n*2;i++){
   auto &d=list[i/2].d[i%2];Counts c;
   if(d.price.empty())continue;
   assert(d.price.size()<=12);
   if(!prove(d,{{0,d.p},{0,2*U},{0,U}},c,0)){
     #pragma omp critical
     {cerr<<"Unproved "<<i/2<<" side "<<i%2<<" nodes "<<c.nodes<<" depth "<<c.deep<<endl;}
     fail++;
   }
   nodes+=c.nodes;pruned+=c.prune;leaves+=c.leaves;depth=max(depth,c.deep);largest=max(largest,c.nodes);
 }
 cout<<"rows "<<n*2<<" evaluated "<<nodes<<" pruned "<<pruned<<" leaves "<<leaves<<" depth "<<depth<<" max nodes "<<largest<<" failed "<<fail<<endl;
 cout<<(fail?"REJECT":n==int(list.size())?"ACCEPT":"PARTIAL")<<endl;return fail!=0;
}
