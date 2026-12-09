#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

// Subset dynamic programming for an exact finite Gibbs permutation sum.
// The output is floating point: this is a diagnostic, not a certificate.
namespace {
using Real=long double;
struct Cell {
    Real z=-std::numeric_limits<Real>::infinity();
    Real e=0, t=0, te=0;
};
void add(Cell &out, const Cell &in, Real edge, Real tag) {
    Real z=in.z+edge, e=in.e+edge, t=in.t+tag;
    Real te=in.te+tag*in.e+edge*in.t+tag*edge;
    if (!std::isfinite(out.z)) {out={z,e,t,te};return;}
    Real high=std::max(out.z,z);
    Real p=std::exp(out.z-high),q=std::exp(z-high),den=p+q;
    out.z=high+std::log(den);
    out.e=(p*out.e+q*e)/den;
    out.t=(p*out.t+q*t)/den;
    out.te=(p*out.te+q*te)/den;
}
}
extern "C" int thermal_dp(int n,const double *input,int tag,
                           double *gradient,double *tag_hessian,
                           double *rank_pmf,double *conditional_entropy) {
    if(n<1 || n>23 || tag<0 || tag>=n) return 1;
    std::vector<Real> a(input,input+n),sorted=a;
    std::sort(sorted.begin(),sorted.end());
    std::vector<Real> edge(n*n);
    for(int r=1;r<=n;r++) for(int j=0;j<n;j++)
        edge[(r-1)*n+j]=r*(a[j]-sorted[r-1]);
    const uint32_t count=uint32_t(1)<<n,all=count-1;
    std::vector<Cell> f(count),b(count);
    f[0].z=0;b[all].z=0;
    for(uint32_t mask=1;mask<count;mask++) {
        int r=__builtin_popcount(mask);
        for(uint32_t rem=mask;rem;rem&=rem-1) {
            int j=__builtin_ctz(rem);
            add(f[mask],f[mask^(uint32_t(1)<<j)],edge[(r-1)*n+j],j==tag?r:0);
        }
    }
    for(uint32_t mm=all;mm-->0;) {
        int r=__builtin_popcount(mm)+1;
        for(uint32_t rem=all^mm;rem;rem&=rem-1) {
            int j=__builtin_ctz(rem);
            add(b[mm],b[mm|(uint32_t(1)<<j)],edge[(r-1)*n+j],j==tag?r:0);
        }
    }
    std::vector<Real> mr(n),mre(n),mrt(n),mrte(n),pr(n),pre(n);
    for(uint32_t mask=0;mask<all;mask++) {
        int r=__builtin_popcount(mask)+1;
        const Cell &left=f[mask];
        for(uint32_t rem=all^mask;rem;rem&=rem-1) {
            int j=__builtin_ctz(rem);
            const Cell &right=b[mask|(uint32_t(1)<<j)];
            Real ed=edge[(r-1)*n+j], td=j==tag?r:0;
            Real p=std::exp(left.z+right.z+ed-f[all].z);
            Real e=left.e+right.e+ed,t=left.t+right.t+td;
            Real te=left.te+right.te+left.t*right.e+right.t*left.e
                   +td*(left.e+right.e)+ed*t;
            mr[j]+=p*r;mre[j]+=p*r*e;mrt[j]+=p*r*t;mrte[j]+=p*r*te;
            if(j==tag){pr[r-1]+=p;pre[r-1]+=p*e;}
        }
    }
    const Real me=f[all].e,mt=f[all].t,mte=f[all].te;
    for(int j=0;j<n;j++) {
        gradient[j]=double(mr[j]+mre[j]-mr[j]*me);
        tag_hessian[j]=double(2*(mrt[j]-mt*mr[j])+mrte[j]-mt*mre[j]
             -mr[j]*mte-me*mrt[j]+2*mt*mr[j]*me);
    }
    for(int r=0;r<n;r++) {
        rank_pmf[r]=double(pr[r]);
        conditional_entropy[r]=pr[r]>0?double(f[all].z+std::log(pr[r])-pre[r]/pr[r]):0;
    }
    return 0;
}
