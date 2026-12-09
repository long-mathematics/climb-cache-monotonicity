#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

using Real=long double;
struct Cell {
    Real z=-std::numeric_limits<Real>::infinity(), e=0;
};
void add(Cell &out, Real z, Real e) {
    if(!std::isfinite(z)) return;
    if(!std::isfinite(out.z)) {out={z,e};return;}
    Real high=std::max(out.z,z),p=std::exp(out.z-high),q=std::exp(z-high),den=p+q;
    out.z=high+std::log(den);
    out.e=(p*out.e+q*e)/den;
}

// Competitors consist of k clusters of multiplicities counts and parameters a.
// Tag is a separately labeled item with parameter zero. Conditional entropy
// omits the constant sum log(counts_j!), which cancels in the desired covariance.
extern "C" int group_entropy(int k, const int *counts, const double *a,
                             double *rank_pmf,double *conditional_entropy,double *rank_logpmf) {
    int n=1;
    size_t total=1;
    std::vector<size_t> stride(k);
    for(int j=0;j<k;j++) {
        if(counts[j]<1) return 1;
        stride[j]=total;total*=counts[j]+1;n+=counts[j];
        if(total>5000000) return 2;
    }
    std::vector<Real> sorted;
    sorted.push_back(0);
    for(int j=0;j<k;j++)for(int t=0;t<counts[j];t++)sorted.push_back(a[j]);
    std::sort(sorted.begin(),sorted.end());
    std::vector<int> rank(total,0);
    for(size_t s=0;s<total;s++) for(int j=0;j<k;j++)
        rank[s]+=(s/stride[j])%(counts[j]+1);
    std::vector<Cell> f(total),b(total),result(n);
    f[0].z=0;b[total-1].z=0;
    for(size_t s=1;s<total;s++) {
        int r=rank[s];
        for(int j=0;j<k;j++) if((s/stride[j])%(counts[j]+1)) {
            auto &in=f[s-stride[j]];
            Real edge=r*(Real(a[j])-sorted[r-1]);
            add(f[s],in.z+edge,in.e+edge);
        }
    }
    for(size_t s=total-1;s-->0;) {
        int r=rank[s]+2;
        for(int j=0;j<k;j++) if((s/stride[j])%(counts[j]+1)<size_t(counts[j])) {
            auto &in=b[s+stride[j]];
            Real edge=r*(Real(a[j])-sorted[r-1]);
            add(b[s],in.z+edge,in.e+edge);
        }
    }
    for(size_t s=0;s<total;s++) {
        int r=rank[s]+1;
        Real edge=-r*sorted[r-1];
        add(result[r-1],f[s].z+b[s].z+edge,f[s].e+b[s].e+edge);
    }
    Cell all;
    for(auto &v:result)add(all,v.z,v.e);
    for(int r=0;r<n;r++) {
        rank_pmf[r]=double(std::exp(result[r].z-all.z));
        rank_logpmf[r]=double(result[r].z-all.z);
        conditional_entropy[r]=double(result[r].z-result[r].e);
    }
    return 0;
}
