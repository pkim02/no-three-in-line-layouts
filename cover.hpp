// Cover finder and integer verifier. No solver library is needed.
// The assistant routine may propose any coefficients. All decisions to
// discard a case are made independently by integer inequalities.
#pragma once
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace grid {
using std::min;
using std::max;
using std::pair;
using std::vector;
using ll = std::int64_t;
using V = vector<int>;

struct Side {
    V individual, group;
    explicit Side(int n = 0) : individual(n), group(n) {}
    void unite(const Side& y) {
        for (int i=0;i<int(group.size());++i) {
            individual[i]=max(individual[i],y.individual[i]);
            group[i]=max(group[i],y.group[i]);
        }
    }
    void tighten(const Side& y) {
        for (int i=0;i<int(group.size());++i) {
            individual[i]=min(individual[i],y.individual[i]);
            group[i]=min(group[i],y.group[i]);
        }
    }
};

struct Limits {
    const Side &x,&y;
    int n;
    // Row indices 0,...,n-1 refer to input multiples,
    // n,...,2n-1 to output multiples, and 2n,...,3n-1 to singletons.
    int operator[](int i) const {
        if (i<n) return x.group[i];
        if (i<2*n) return y.group[i-n];
        i-=2*n;
        return min(min(x.individual[i],y.individual[i]),min(x.group[i],y.group[i]));
    }
};

// The remainder on each singleton always completes a valid cover.
// A failed numerical search can therefore only waste time or leave a
// case unresolved. The weights are in units of 1 / SCALE.
constexpr int SCALE=12000;
using Cover=vector<pair<int,int>>;

struct Verifier {
    int n;
    vector<V> sets;
    vector<Cover> bank;
    long long solves=0, checks=0, failures=0;
    explicit Verifier(const V& d) : n(int(d.size())),sets(2*n) {
        for (int i=0;i<n;++i) for (int j=0;j<n;++j)
            if (d[j]%d[i]==0) {
                sets[i].push_back(j);
                sets[n+j].push_back(i);
            }
    }

    Cover complete(const V& proposed) const {
        if (int(proposed.size())!=2*n) throw std::runtime_error("bad cover length");
        V need(n,SCALE);
        Cover ans;
        for (int j=0;j<2*n;++j) {
            const int w=proposed[j];
            if (w<0 || w>SCALE) throw std::runtime_error("bad weight");
            if (!w) continue;
            ans.emplace_back(j,w);
            for (int i:sets[j]) need[i]=max(0,need[i]-w);
        }
        for (int i=0;i<n;++i) if (need[i]>0) ans.emplace_back(2*n+i,need[i]);
        return ans;
    }
    static bool excludes(const Cover& cover,const Limits& cap,int goal) {
        ll budget=ll(goal)*SCALE;
        for (const auto& [j,w]:cover) {
            budget-=ll(w)*cap[j];
            if (budget<=0) return false;
        }
        return true;
    }

    // Simplex here is a source of hints only. It handles a packing LP
    // with nonnegative right sides and the all-zero feasible point.
    V suggest(const Limits& b,int goal) {
        ++solves;
        V cost(n), out(2*n), use, pos(n,-1);
        int sum=0;
        for (int i=0;i<n;++i) {
            cost[i]=b[2*n+i];
            sum+=cost[i];
        }
        if (sum<goal) return out;
        V var;
        for (int j=0;j<2*n;++j) if (b[j]<goal) {
            int total=0;
            for (int i:sets[j]) total+=cost[i];
            if (total<=b[j]) continue;
            use.push_back(j);
            for (int i:sets[j]) if (cost[i] && pos[i]<0) {
                pos[i]=int(var.size());
                var.push_back(i);
            }
        }
        const int k=int(var.size()), r=int(use.size()), m=r+k;
        if (!k) return out;
        V col(k), row(m);
        std::iota(col.begin(),col.end(),0);
        std::iota(row.begin(),row.end(),k);
        vector<double> tab((m+1)*(k+1));
        auto A=[&](int i){return tab.data()+i*(k+1);};
        for (int i=0;i<r;++i) {
            int j=use[i];
            for (int v:sets[j]) if (pos[v]>=0) A(i)[pos[v]]=1.0;
            A(i)[k]=b[j];
        }
        for (int i=0;i<k;++i) {
            A(r+i)[i]=1.0;
            A(r+i)[k]=cost[var[i]];
            A(m)[i]=-1.0;
        }
        // Each pivot exchanges a basic variable with a nonbasic one.
        constexpr double eps=1e-9;
        for (int step=0;step<8*(m+k)+100;++step) {
            int c=-1;
            for (int j=0;j<k;++j) if (A(m)[j]<-eps &&
                (c<0 || A(m)[j]<A(m)[c]-eps ||
                 (std::abs(A(m)[j]-A(m)[c])<eps && col[j]<col[c]))) c=j;
            if (c<0) break;
            int v=-1;
            double best=0;
            for (int i=0;i<m;++i) if (A(i)[c]>eps) {
                double q=A(i)[k]/A(i)[c];
                if (v<0 || q<best-eps || (std::abs(q-best)<eps && row[i]<row[v])) {
                    v=i;
                    best=q;
                }
            }
            if (v<0) break;
            double *pv=A(v);
            double factor=1.0/pv[c];
            pv[c]=1.0;
            for (int j=0;j<=k;++j) pv[j]*=factor;
            for (int i=0;i<=m;++i) if (i!=v) {
                double *p=A(i);
                double q=p[c];
                if (std::abs(q)<eps) continue;
                p[c]=0;
                for (int j=0;j<=k;++j) p[j]-=q*pv[j];
            }
            std::swap(row[v],col[c]);
        }
        for (int j=0;j<k;++j) if (k<=col[j] && col[j]<k+r) {
            double u=A(m)[j];
            if (std::isfinite(u) && u>0)
                out[use[col[j]-k]]=int(std::lround(SCALE*min(1.0,u)));
        }
        return out;
    }

    bool reject(const Side& x,const Side& y,int goal) {
        ++checks;
        const Limits b{x,y,n};
        for (auto it=bank.rbegin();it!=bank.rend();++it)
            if (excludes(*it,b,goal)) return true;
        auto cert=complete(suggest(b,goal));
        if (!excludes(cert,b,goal)) {
            ++failures;
            return false;
        }
        bank.push_back(std::move(cert));
        return true;
    }
};
} // namespace grid

