// Second check. Bin the actual grid cells by projection and congruence.
// This does not compute any intersections of lines with the square.
#include <vector>
#include <algorithm>
#include <iostream>
#include <set>
#include <map>
#include <numeric>
#include <cstdlib>
#include <cassert>
using namespace std;
struct Cell{int x,y;};
using Bucket=vector<Cell>;
struct Scan {
 int h,H,s,a,b,top,alpha=0;
 vector<int> d,K,hi,grp;
 vector<vector<int>> members;
 map<int,vector<Bucket>> bins;
 Scan(int h,int H,int s,int a,int b):h(h),H(H),s(s),a(a),b(b),top(h*(a+b)) {
    assert(gcd(a,b)==1);
    while((alpha*b-1)%a!=0)++alpha;
    for(int r=1;r<=H;++r)if(H%r==0){
        int k=r/gcd(r,s);
        d.push_back(r);K.push_back(k);
        if(bins.count(k))continue;
        auto& rows=bins[k];
        rows.resize((top+1)*k);
        for(int x=0;x<=h;++x)for(int y=0;y<=h;++y){
            int z=b*x+a*y;
            assert((x-alpha*z)%a==0);
            int R=(x-alpha*z)/a;
            rows[k*z+(R%k+k)%k].push_back({x,y});
        }
    }
    hi.resize(d.size());grp.resize(d.size());members.resize(d.size());
    for(int i=0;i<int(d.size());++i)for(int j=0;j<int(d.size());++j)
        if(d[j]%d[i]==0)members[i].push_back(j);
 }
 int count=0;
 void scan(int J) {
    int n=int(d.size()),width=2*h+1;
    vector<vector<const Bucket*>> source(n);
    vector<vector<Cell>> normals(n);
    for(int r=0;r<n;++r){
        int mod=J*d[r]/K[r];
        for(int t=1;t*t<=2*mod;++t){
            for(int x=-t;x<=t;++x){
                int y=t-abs(x);
                if((a*x-b*y)%mod==0)normals[r].push_back({x,y});
            }
            if(normals[r].size())break;
        }
        assert(normals[r].size());
    }
    vector<int> u(n),vals,groups(n),freq(width*width*2);
    vector<const vector<Bucket>*> prefix(n);
    for(int i=0;i<n;++i)prefix[i]=&bins[K[i]];
    for(int R=0;R<H/s;++R) {
        vector<int> residue(n);
        for(int i=0;i<n;++i)residue[i]=R%K[i];
        for(int z=1;z<top;++z){
            int total=0;
            for(int i=0;i<n;++i){
                u[i]=0;
                source[i].clear();
                for(int e : {z-J*d[i],z+J*d[i]})if(0<=e&&e<=top){
                   const auto& list=(*prefix[i])[e*K[i]+residue[i]];
                   u[i]+=min(2,(int)list.size());
                   if(list.size())source[i].push_back(&list);
                }
                total+=u[i];
            }
            if(total<h+3)continue;
            bool ok=true;
            for(int i=0;i<n;++i){
                int best=0;
                for(int j:members[i])best+=u[j];
                if(best>2)for(auto [nx,ny]:normals[i]){
                    vals.clear();
                    int cur=0;
                    for(int j:members[i])for(auto list:source[j]){
                        for(auto [x,y]:*list){
                            int key=nx*x+ny*y+width*width;
                            assert(key>=0&&key<int(freq.size()));
                            if(!freq[key])vals.push_back(key);
                            if(++freq[key]<=2)++cur;
                        }
                    }
                    for(int v:vals)freq[v]=0;
                    best=min(best,cur);
                }
                groups[i]=best;
                if(i==0&&best<h+3){ok=false;break;}
            }
            if(ok){
                ++count;
                for(int i=0;i<n;++i){
                    hi[i]=max(hi[i],u[i]);
                    grp[i]=max(grp[i],groups[i]);
                }
            }
        }
    }
 }
 void print(){
     cout<<count;
     for(auto v:hi)cout<<" "<<v;
     for(auto v:grp)cout<<" "<<v;
     cout<<endl;
 }
};
int main(int argc,char**argv){
 assert(argc==6);
 Scan test(atoi(argv[1]),atoi(argv[2]),atoi(argv[3]),atoi(argv[4]),atoi(argv[5]));
 for(int J:{1,2,3,5})test.scan(J);
 test.print();
}

