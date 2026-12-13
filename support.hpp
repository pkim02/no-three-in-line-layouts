// Final filter, used only for the surviving directions. At every
// center phase we count sites allowed by the denominator congruences.
// The line count is a relaxation. Denominator matching across the two
// squares is handled only by the common multiplicity bounds.
#pragma once
namespace grid {
int floor_div(int x,int d) { return x/d-(x%d<0); }
int ceil_div(int x,int d) { return -floor_div(-x,d); }

using Point=pair<int,int>;
vector<Direction> short_normals(int a,int b,int index) {
    vector<Direction> ans;
    const int bound=root(2*index);
    for (int u=1;u<=bound;++u) {
        for (int i=0;i<=u;++i) for (int sign:{1,-1}) {
            int j=sign*(u-i);
            if (sign<0 && (!i || !j)) continue;
            if ((a*i-b*j)%index==0) ans.emplace_back(i,j);
        }
        if (!ans.empty()) break;
    }
    if (ans.empty()) throw std::runtime_error("empty direction list");
    return ans;
}

Side Family::support(int t,Direction v,int goal) const {
    auto [a,b]=v;
    const int width=t*(a+b);
    // (z,R)=(b X+a Y, u Y+c X) with b*u-a*c=1.
    int u=0;
    while ((b*u-1)%a) ++u;
    int c=(b*u-1)/a;
    vector<V> reduce(n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j)
        if (d[j]%d[i]==0) reduce[i].push_back(j);
    Side envelope(n);
    vector<vector<Point>> sites(n);
    vector<Point> pool;
    for (int J:{1,2,3,5}) {
        vector<vector<Direction>> rays(n);
        int largest=0;
        for (int i=0;i<n;++i) {
            rays[i]=short_normals(a,b,J*q[i]);
            for (auto [r,h]:rays[i]) largest=max(largest,r+std::abs(h));
        }
        int radius=t*largest;
        V used(2*radius+1), changed;
        for (int z=1;z<width;++z) for (int R=0;R<H/s;++R) {
            int X0=u*z-a*R,Y0=b*R-c*z;
            Side choice(n);
            int sum=0;
            for (int i=0;i<n;++i) {
                sites[i].clear();
                for (int sign:{1,-1}) {
                    int delta=sign*J*d[i];
                    if (z+delta<0 || z+delta>width) continue;
                    // All possible sites. The free parameter runs in
                    // a whole residue class modulo k[i].
                    int X=X0+u*delta,Y=Y0-c*delta;
                    int lo=ceil_div(-X,a*k[i]),hi=floor_div(t-X,a*k[i]);
                    if (b) {
                        lo=max(lo,ceil_div(Y-t,b*k[i]));
                        hi=min(hi,floor_div(Y,b*k[i]));
                    } else if (Y<0 || Y>t) continue;
                    if (lo>hi) continue;
                    choice.individual[i]+=min(2,hi-lo+1);
                    for (int l=lo;l<=hi;++l) sites[i].emplace_back(X+a*k[i]*l,Y-b*k[i]*l);
                }
                sum+=choice.individual[i];
            }
            if (sum<goal) continue;
            bool feasible=true;
            for (int i=0;i<n;++i) {
                int best=0;
                pool.clear();
                for (int j:reduce[i]) {
                    best+=choice.individual[j];
                    pool.insert(pool.end(),sites[j].begin(),sites[j].end());
                }
                if (best>2) for (auto [r,h]:rays[i]) {
                    // Two per ordinary line, even when the normal
                    // is not primitive in the surrounding square.
                    int value=0;
                    changed.clear();
                    for (auto [x,y]:pool) {
                        int id=r*x+h*y+radius;
                        if (!used[id]) changed.push_back(id);
                        if (used[id]<2) {
                            ++used[id];
                            if (++value>=best) break;
                        }
                    }
                    for (int id:changed) used[id]=0;
                    best=min(best,value);
                }
                choice.group[i]=best;
                if (d[i]==1 && best<goal) { feasible=false; break; }
            }
            if (feasible) envelope.unite(choice);
        }
    }
    return envelope;
}
} // namespace grid

