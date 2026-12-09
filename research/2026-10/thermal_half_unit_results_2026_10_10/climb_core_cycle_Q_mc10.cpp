#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <cstdlib>
#include <vector>
struct State {std::array<unsigned char,11> r, inv; long double p;};
int main(int argc, char**argv){
 std::vector<long double> a;long double z;while(std::cin>>z)a.push_back(z);int n=a.size();if(n<2||n>10)return 1;
 std::vector<State>P;size_t cap=1;for(int j=2;j<=n;j++)cap*=j;P.reserve(cap);std::array<unsigned char,11> r;for(int j=0;j<n;j++)r[j]=j+1;long double maxe=0;for(int j=0;j<n;j++)maxe+=(j+1)*a[j];long double Z=0,M=0;
 do{State s;s.r=r;long double e=0;for(int j=0;j<n;j++){s.inv[r[j]]=j;e+=r[j]*a[j];}s.p=expl(e-maxe);Z+=s.p;M+=r[0]*s.p;P.push_back(s);}while(std::next_permutation(r.begin(),r.begin()+n));
 for(auto &s:P)s.p/=Z;M/=Z;std::vector<long double> neg(n,0),negcycle(n,0),cov(n,0),covcycle(n,0);
 long long samples=argc>1?atoll(argv[1]):0; long double totalneg2=0;
 std::vector<double> weights;for(auto &q:P)weights.push_back((double)q.p);std::discrete_distribution<size_t> dist(weights.begin(),weights.end());std::mt19937_64 rng(478281);
 long long iterations=samples?samples:(long long)P.size()*P.size();
 for(long long index=0;index<iterations;index++){auto &R=P[samples?dist(rng):index/P.size()];auto &S=P[samples?dist(rng):index%P.size()];int dr=R.r[0]-S.r[0];if(!dr)continue;long double weight=samples?1.L/samples:R.p*S.p;long double curcycle=0;int d[11]={0};int j=0;do{d[j]=R.r[j]-S.r[j];j=R.inv[S.r[j]];}while(j!=0);int dt=0,dc=0;for(int k=n-1;k>=1;k--){dt+=R.r[k]-S.r[k];dc+=d[k];long double t=dr*dt, c=dr*dc;cov[k]+=weight*t;covcycle[k]+=weight*c;if(t<0)neg[k]-=weight*t;if(c<0){negcycle[k]-=weight*c;curcycle-=2*sinhl((a[k]-a[k-1])/2)*c;}}totalneg2+=weight*curcycle*curcycle;}
 long double raw=2*M-1,cyc=raw,g=M;for(int k=1;k<n;k++){long double f=2*sinhl((a[k]-a[k-1])/2);raw-=f*neg[k];cyc-=f*negcycle[k];g+=(a[k]-a[k-1])*cov[k]/2;}
 if(samples){long double totalneg=2*M-1-cyc;std::cout<<"MC samples "<<samples<<" cycle_Q stderr "<<sqrtl((totalneg2-totalneg*totalneg)/samples)<<"\n";}
 std::cout<<std::setprecision(20)<<"mean "<<M<<" actual_gradient "<<g<<" raw_Q "<<raw<<" cycle_Q "<<cyc<<"\n";
 for(int k=1;k<n;k++)std::cout<<k<<" neg "<<neg[k]<<" cycle_neg "<<negcycle[k]<<" covariance "<<cov[k]<<" cycle_covariance "<<covcycle[k]<<"\n";
}
