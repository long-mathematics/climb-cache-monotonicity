#include <vector>
#include <cmath>
#include <algorithm>
extern "C" int gap_dp(int n,const double* bb,const double* ss,double* out,double* lossout,double* energyout){
 if(n<2||n>20)return 1;
 size_t N=1ull<<n;
 std::vector<long double>b(n),s(n),psi(n),phi(n),A(n*n),w(n*n),pre(n+1,0),sum(N,0);
 for(int j=0;j<n;j++){b[j]=bb[j];s[j]=ss[j];pre[j+1]=pre[j]+b[j];if(j)psi[j]=psi[j-1]+s[j]*(b[j]-b[j-1]);phi[j]=b[j]*s[j]-psi[j];}
 for(int j=0;j<n;j++)for(int k=0;k<n;k++){A[j*n+k]=psi[j]+phi[k]-b[j]*s[k];w[j*n+k]=expl(-A[j*n+k]);}
 std::vector<long double>f(N,0),fd(N,0),fd2(N,0),back(N,0),bd(N,0),tw(n+1,0),tde(n+1,0);f[0]=back[0]=1;
 for(size_t mask=1;mask<N;mask++){
  int sz=__builtin_popcountll(mask);int k=sz-1;int bk=n-sz;
  size_t low=mask&-mask;int jj=__builtin_ctzll(low);sum[mask]=sum[mask^low]+b[jj];
  for(size_t bits=mask;bits;bits&=bits-1){int j=__builtin_ctzll(bits);size_t prev=mask^(1ull<<j);auto wij=w[j*n+k],a=A[j*n+k];f[mask]+=wij*f[prev];fd[mask]+=wij*(fd[prev]+a*f[prev]);fd2[mask]+=wij*(fd2[prev]+2*a*fd[prev]+a*a*f[prev]);auto bw=w[j*n+bk],ba=A[j*n+bk];back[mask]+=bw*back[prev];bd[mask]+=bw*(bd[prev]+ba*back[prev]);}
 }
 long double Z=f[N-1],ED=fd[N-1]/Z;
 for(size_t mask=1;mask<N-1;mask++){int k=__builtin_popcountll(mask);size_t other=(N-1)^mask;long double td=sum[mask]-pre[k];long double ww=f[mask]*back[other];long double dd=fd[mask]*back[other]+f[mask]*bd[other];tw[k]+=td*ww;tde[k]+=td*dd;}
 for(int k=1;k<n;k++){out[k-1]=(double)((tde[k]-ED*tw[k])/Z);lossout[k-1]=(double)(tw[k]/Z);}
 energyout[0]=(double)ED;energyout[1]=(double)(fd2[N-1]/Z-ED*ED);return 0;
}
