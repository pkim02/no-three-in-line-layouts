// Nonsingular projective repackings of dense no-three sets.
// Compile as C++20, for example c++ -O3 -std=c++20 verify.cpp -o verify.
// Arguments are grid sides, not coordinate diameters.
#include "cover.hpp"
#include <array>
#include <chrono>
#include <cstdlib>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <map>
#include <set>
#include <string>

namespace grid {
using std::cout;
using std::endl;
using std::gcd;
using Direction=pair<int,int>;

int root(int x) {
    int r=0;
    while (ll(r+1)*(r+1)<=x) ++r;
    return r;
}
int ipow(int p,int e) {
    int z=1;
    while (e-->0) z*=p;
    return z;
}

// Factorwise sieving. For each exponent split the two upper level sets
// cover the population. We use the continuous upper bounds at t0.
// A failure persists for all t >= t0, since their summed intercept is 4.
vector<pair<int,int>> factors(int p,int top,int t0) {
    vector<pair<int,int>> ans;
    for (int w=0;w<=top;++w) for (int g=0;g<=w;++g) {
        const int W=ipow(p,w);
        bool keep=true;
        for (int j=1;j<=w;++j) {
            int k=w+1-j;
            ll x=ll(root(2*ipow(p,min(j,g))))*(W/ipow(p,j));
            ll y=ll(root(2*ipow(p,min(k,w-g))))*(W/ipow(p,k));
            if (4LL*W+2LL*t0*(x+y)<ll(t0+3)*W) keep=false;
        }
        if (keep) ans.emplace_back(W,ipow(p,g));
    }
    return ans;
}

V divisors(int H) {
    V d;
    for (int i=1;ll(i)*i<=H;++i) if (H%i==0) {
        d.push_back(i);
        if (H/i!=i) d.push_back(H/i);
    }
    std::sort(d.begin(),d.end());
    return d;
}

// Write a primitive tangent, up to the symmetries of a square, as
// (a,-b), a>=b>=0. A normal (x,y) in the loop indexes levels xX+yY.
struct Short { int norm=0, loss=0, span=0; };
std::map<int,vector<Short>> memo;
Short shortest(Direction v,int q) {
    auto [a,b]=v;
    auto &row=memo[q];
    int key=a*(a+1)/2+b;
    if (key>=int(row.size())) row.resize(2*key+8);
    auto &s=row[key];
    if (s.norm) return s;
    int r=root(2*q);
    for (int h=1;h<=r;++h) {
        for (int x=0;x<=h;++x) {
            int y=h-x;
            if ((a*x-b*y)%q && (a*x+b*y)%q) continue;
            if (!s.norm || x*y>s.loss) s={h,x*y,max(x,y)};
        }
        if (s.norm) return s;
    }
    throw std::runtime_error("no short normal");
}

int parallel_bound(Direction v,int q,int h) {
    auto [norm,loss,span]=shortest(v,q);
    int w=h*norm;
    int lines=w/q+1;
    if (h<span || w<2*loss) return lines;
    int inside=w-2*loss;
    int twice=inside/q+1;
    // For the two intervals to attain both maxima, a common residue
    // must meet [0,w mod q] and [loss,loss+(inside mod q)] modulo q.
    if (loss%q>w%q && loss%q+inside%q<q) --twice;
    return lines+twice;
}

// On the small indices we can enumerate all Hermite normal forms.
// A basis is (A,0),(B,C) with A*C=q and 0<=B<A. It suffices
// to look at one closest x-coordinate for each y divisible by C.
int lattice_norm(int q) {
    if (q>100) return root(2*q);
    static int memoized[101]{};
    int& best=memoized[q];
    if (best) return best;
    for (int A=1;A<=q;++A) if (q%A==0) {
        int C=q/A;
        for (int B=0;B<A;++B) {
            int m=A;
            for (int j=1;j*C<m;++j) {
                int r=j*B%A;
                m=min(m,j*C+min(r,A-r));
            }
            best=max(best,m);
        }
    }
    return best;
}

struct Family {
    V d,q,k,norm;
    int n,s,H;
    Family(V values,int scale,int height):d(std::move(values)),n(int(d.size())),s(scale),H(height) {
        for (int x:d) {
            int r=gcd(x,s);
            q.push_back(r);
            k.push_back(x/r);
            norm.push_back(lattice_norm(r));
        }
    }
    Side base(int t,int each) const {
        Side z(n);
        for (int i=0;i<n;++i) {
            int h=t/k[i];
            z.individual[i]=each;
            z.group[i]=!h ? 1 : h*h<q[i] ? 2 : 2*(1+h*norm[i]/q[i]);
        }
        return z;
    }
    Side tilted(int t,Direction v) const {
        auto [a,b]=v;
        int width=t*(a+b);
        Side z(n);
        for (int i=0;i<n;++i) {
            int h=t/k[i];
            z.group[i]=!h ? 1 : h*h<q[i] ? 2 : parallel_bound(v,q[i],h);
            if (d[i]>=width) continue;
            int c=1;
            if (a<=h || 2*d[i]<=width) ++c;
            if (a<=h && 2*d[i]<=width-k[i]*a*b) ++c;
            if (a<=h && 2*d[i]<=width-2*k[i]*a*b) ++c;
            z.individual[i]=c;
        }
        return z;
    }
    Side support(int t,Direction v,int goal) const;
};

struct Item {
    Direction dir;
    Side cap;
    bool detailed=false;
};
using Frames=vector<Item>;

Frames enumerate(const Family& f,int t,int goal) {
    Frames list;
    for (int a=1;a<=t;++a) for (int b=0;b<=a;++b) if (gcd(a,b)==1) {
        Direction v{a,b};
        Side z=f.tilted(t,v);
        if (std::accumulate(z.individual.begin(),z.individual.end(),0)<goal) continue;
        list.push_back({v,std::move(z)});
    }
    return list;
}
Side envelope(const Frames &f,int n) {
    Side z(n);
    for (const Item& u:f) z.unite(u.cap);
    return z;
}

struct Stats {
    ll profiles=0, ranges=0, tipped=0, tested=0, detailed=0, opened=0;
    ll solves=0, checks=0;
    std::map<int,ll> by_side, pending;
} totals;

int verbose=0;
void unresolved(int t,int H,int s,const std::string &why,Direction x={0,0},Direction y={0,0}) {
    cout<<"open "<<t+1<<" "<<H<<" "<<s<<" "<<why<<" "<<x.first<<" "<<x.second
        <<" "<<y.first<<" "<<y.second<<endl;
    ++totals.opened;

}

struct Profile {
    int n,H,s;
    Family X,Y;
    Verifier proof;
    Profile(int height,int scale,const V& d)
        :n(int(d.size())),H(height),s(scale),X(d,s,H),Y(V(d.rbegin(),d.rend()),H/s,H),proof(d) {}
    void single(int t) {
        int target=t+3;
        ++totals.tipped;
        ++totals.by_side[t+1];
        if (H%2 || !proof.reject(X.base(t,2),Y.base(t,2),target)) {
            unresolved(t,H,s,H%2?"odd":"two");
            return;
        }
        Frames left=enumerate(X,t,target),right=enumerate(Y,t,target);
        if (left.empty() || right.empty()) return;
        Side u=envelope(left,n),v=envelope(right,n);
        if (proof.reject(u,v,target)) return;
        auto shrink=[&](Frames& a,const Side& b,bool forward) {
            a.erase(std::remove_if(a.begin(),a.end(),[&](const Item& z) {
                return forward?proof.reject(z.cap,b,target):proof.reject(b,z.cap,target);
            }),a.end());
        };
        for (int repeat=0;repeat<3;++repeat) {
            auto old=left.size()+right.size();
            shrink(left,v,true);
            if (left.empty()) return;
            u=envelope(left,n);
            shrink(right,u,false);
            if (right.empty()) return;
            v=envelope(right,n);
            if (old==left.size()+right.size()) break;
        }
        if (verbose>=2) cout<<"join "<<t+1<<" "<<H<<" "<<s<<" "<<left.size()<<" "<<right.size()<<endl;
        for (auto &x:left) for (auto &y:right) {
            ++totals.tested;
            if (proof.reject(x.cap,y.cap,target)) continue;
            ++totals.detailed;
            ++totals.pending[t+1];
            if (verbose) cout<<"detail "<<t+1<<" "<<H<<" "<<s<<" "<<x.dir.first<<" "<<x.dir.second
                             <<" "<<y.dir.first<<" "<<y.dir.second<<endl;
            if (!x.detailed) {
                x.cap.tighten(X.support(t,x.dir,target));
                x.detailed=true;
            }
            if (proof.reject(x.cap,y.cap,target)) continue;
            if (!y.detailed) {
                y.cap.tighten(Y.support(t,y.dir,target));
                y.detailed=true;
            }
            if (!proof.reject(x.cap,y.cap,target)) unresolved(t,H,s,"phase",x.dir,y.dir);
        }
    }
    // Every cap furnished by base(r) is also valid on [0,t]^2 for t<=r.
    void interval(int l,int r) {
        ++totals.ranges;
        if (proof.reject(X.base(r,4),Y.base(r,4),l+3)) return;
        if (l==r) return single(l);
        int mid=(l+r)/2;
        interval(l,mid);
        interval(mid+1,r);
    }
};
} // namespace grid
#include "support.hpp"

int main(int argc,char**argv) {
    using namespace grid;
    bool writeHints=argc==3 && std::string(argv[1])=="--hints";
    std::ofstream hints;
    if (writeHints) {
        if (std::filesystem::exists(argv[2])) throw std::runtime_error("choose an unused filename");
        hints.open(argv[2]);
        if (!hints) throw std::runtime_error("cannot write hints");
        argc=1;
    }
    int lo=argc>1?std::stoi(argv[1]):75;
    int hi=argc>2?std::stoi(argv[2]):958;
    verbose=argc>3?std::stoi(argv[3]):0;

    if (lo<75 || hi<lo || hi>10000) throw std::runtime_error("range");
    auto start=std::chrono::steady_clock::now();
    auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};
    auto two=factors(2,10,lo-1),three=factors(3,6,lo-1),five=factors(5,4,lo-1),seven=factors(7,2,lo-1);
    cout<<"sides "<<lo;
    if (hi>=958) cout<<" and up";
    else cout<<" through "<<hi;
    cout<<", prime menus "<<two.size()<<" "<<three.size()<<" "<<five.size()<<" "<<seven.size()<<endl;
    int limit=0;
    for (auto [a,x]:two) for (auto [b,y]:three) for (auto [c,z]:five) for (auto [d,w]:seven) {
        int H=a*b*c*d,s=x*y*z*w;
        if (s>H/s) continue; // invert the projectivity
        V D=divisors(H);
        int top=4*int(D.size())-3;
        limit=max(limit,top+1);
        if (lo-1>top) continue;
        Profile p(H,s,D);
        p.interval(lo-1,min(top,hi-1));
        if (writeHints) {
            hints << H << " " << s << " " << p.proof.bank.size() << '\n';
            for (const auto &cert:p.proof.bank) {
                bool first=true;
                for (auto [row,num]:cert) if (row<int(2*D.size())) {
                    if (!first) hints << ' ';
                    hints << row << ' ' << num;
                    first=false;
                }
                hints << '\n';
            }
        }
        ++totals.profiles;
        totals.solves+=p.proof.solves;
        totals.checks+=p.proof.checks;
        if (verbose && totals.profiles%100==0) cout<<"at "<<totals.profiles<<" "<<elapsed()<<endl;
    }
    for (auto [N,t]:totals.by_side) cout<<"side "<<N<<" frames "<<t<<" detailed "<<totals.pending[N]<<'\n';
    cout<<"last side allowed by divisor count "<<limit<<"\n"
        <<"profiles "<<totals.profiles<<" intervals "<<totals.ranges<<" frames "<<totals.tipped
        <<" joint "<<totals.tested<<" detailed "<<totals.detailed<<" checks "<<totals.checks
        <<" suggested "<<totals.solves<<" seconds "<<elapsed()<<endl;
    if (writeHints) {
        hints.close();
        if (!hints) throw std::runtime_error("incomplete hints");
    }
    cout<<(totals.opened?"UNRESOLVED ":"VERIFIED ")<<totals.opened<<endl;
    return totals.opened?1:0;
}

