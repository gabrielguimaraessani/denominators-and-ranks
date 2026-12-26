// Point search by sums of squares. See README.md.
// Candidate filters do not establish nonexistence.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <cmath>
#include <numeric>
#include <vector>
using namespace std;
using I=long long;
using H=__int128_t;
using W=uint64_t;

struct Filter{
 int p;
 int stride;
 vector<W> bits;
 Filter(int P,I r,I l,I D,I c,int N):p(P),stride((N/64+8)/8*8),bits(stride*p){
  vector<int> qr(p),ok(p*p);
  for(int i=0;i<p;i++)qr[(i*i)%p]=1;
  for(I i=0;i<p;i++)for(I j=0;j<p;j++){
   I u=i*i-j*j,v=2*i*j;
   I m=(r*u-l*v)%p,b=(l*u+r*v)%p;
   ok[i*p+j]=qr[(D%p)*((m*m+(4*c%p)*b*b)%p)%p];
  }
  for(int i=0;i<p;i++){
    W w=0;
    for(int j=0;j<64;j++)w|=W(ok[i*p+j%p])<<j;
    vector<W> at(p); at[0]=w;
    for(int j=1;j<p;j++){w=(w>>1)|(W(ok[i*p+(j+63)%p])<<63);at[j]=w;}
    for(int j=0;j<stride;j++)bits[i*stride+j]=at[(j*64)%p];
  }
 }
};
bool search(int t,I d,I r,I l,int N){
 I c=20LL*t*t-1;
 vector<Filter> filtros;
 for(int p:{7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97}){
  if((H(d)*c*(4*c-1))%p==0)continue;
  filtros.emplace_back(p,r,l,d,c,N);
 }
 int n=filtros.size();
 const W *pointers[32];
 vector<W> tmp(filtros[0].stride);
 for(I i=1;i<=N;i++){
  for(int k=0;k<n;k++){
    pointers[k]=&filtros[k].bits[(i%filtros[k].p)*filtros[k].stride];
  }
  int length=i/64+1;
  for(int j=0;j<length;j++)
    tmp[j]=(i%2?0x5555555555555555ULL:0xaaaaaaaaaaaaaaaaULL);
  for(int k=0;k<n;k++)
    for(int j=0;j<length;j++)tmp[j]&=pointers[k][j];
  for(I j0=0;j0<=i;j0+=64){
   W z=tmp[j0/64];
   while(z){
    I j=j0+__builtin_ctzll(z);z&=z-1;
    if(j>i)break;
    I u=i*i-j*j,v=2*i*j;
    I m=abs(r*u-l*v),b=abs(l*u+r*v);
    if(!m||!b)continue;
    I g=gcd(m,b);m/=g;b/=g;
    H Y=H(m)*m+H(b)*b;
    H X=Y+H(4*c-1)*b*b;
    if(X%d||Y%d)continue;
    X/=d;Y/=d;
    I k=llroundl(sqrtl((long double)X));if(H(k)*k!=X)continue;
    I h=llroundl(sqrtl((long double)Y));if(H(h)*h!=Y)continue;
    cout<<t<<","<<c<<","<<m<<","<<b<<","<<d<<","<<h<<","<<k<<endl;
    return true;
   }
  }
 }
 return false;
}
int main(int argc,char**argv){
 int N=argc>1?atoi(argv[1]):4000;
 if(N>300000||N<1)return 1;
 int t;I d;
 while(cin>>t>>d){
  if(t<1||t>500||d<2||d>20000000)return 1;
  bool ok=false;
  for(I l=1;2*l*l<=d&&!ok;l++){
    I r=llround(sqrt(double(d-l*l)));if(r*r+l*l!=d)continue;
    for(int s:{1,-1})if(search(t,d,r,s*l,N)||search(t,d,l,s*r,N)){ok=true;break;}
  }
 }
}
