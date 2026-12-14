// Optional C++17 verifier of the box trees emitted by retained.py --export.
// Square roots use verified integer inequalities. Endpoint costs are integers.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

using I = std::int64_t;
using Point = std::array<int,7>;
constexpr I INF = I(1)<<56;

// We only add at most 7 axis costs and 192 sign costs of magnitude < 2^40.
void check(bool ok) { if (!ok) throw std::runtime_error("invalid box certificate"); }
int root(I v) {
    check(v>=0 && v<(I(1)<<45));
    int u=static_cast<int>(std::sqrt(double(v)));
    if (I(u)*u>v) --u;
    if (I(u+1)*(u+1)<=v) ++u;
    check(I(u)*u<=v && I(u+1)*(u+1)>v);
    return u;
}
int upper(I v) { return v ? root(v-1)+1 : 0; }

struct Range {
    int offset;
    std::vector<std::vector<I>> levels;
    void read(int h) {
        offset=8*h;
        std::vector<I> a(2*offset+1);
        for (auto &x:a) {
            std::cin>>x;
            check(std::cin.good() && x>-(I(1)<<40) && x<(I(1)<<40));
        }
        levels.clear();
        levels.push_back(std::move(a));
        for (int k=1; 2*k<=2*offset+1; k*=2) {
            const auto &v=levels.back();
            std::vector<I> row(v.size()-k);
            for (std::size_t i=0;i<row.size();i++) row[i]=std::min(v[i],v[i+k]);
            levels.push_back(std::move(row));
        }
    }
    I operator()(int l,int r) const {
        check(l<=r && l>=-offset && r<=offset);
        int j=0;
        while (2*(1<<j)<=r-l+1) ++j;
        const auto &row=levels[j];
        return std::min(row[l+offset],row[r+offset+1-(1<<j)]);
    }
};

struct Test {
    int h,n,m,a,t,k;
    I charge,target,empty=0,accepted=0,failed=0;
    Range stay,lost,pair,single,bare;
    std::array<std::vector<int>,2> words;
    void read(int grid) {
        h=grid;
        std::cin>>n>>m>>a>>t>>target>>charge;
        check(std::cin.good() && (n==79 || n==80) && m>=11 && m<32 && a>=1 && a<7
              && t>=0 && 2*t<=a && -INF<target && target<INF
              && charge>=0 && charge<=100000000);
        k=a-2*t;
        for (int i=0;i<128;i++) {
            int parity=0;
            for (int j=0;j<7;j++) parity^=(i>>j)&1;
            words[parity].push_back(i);
        }
        for (Range *v:{&stay,&lost,&pair,&single,&bare}) v->read(h);
    }

    bool tighten(Point &lo, Point &hi) const {
        I r=I(7)*h*h;
        for (int step=0;step<3;step++) {
            for(int i=5;i>=0;--i) lo[i]=std::max(lo[i],lo[i+1]);
            for(int i=1;i<7;++i) hi[i]=std::min(hi[i],hi[i-1]);
            I p=0,q=0;
            for(int i=0;i<7;i++) {
                if (lo[i]>hi[i]) return false;
                p+=I(lo[i])*lo[i]; q+=I(hi[i])*hi[i];
            }
            if (p>r || q<r) return false;
            bool changed=false;
            for(int i=0;i<7;i++) {
                int x=lo[i],y=hi[i];
                lo[i]=std::max(x,root(std::max(I(0),r-q+I(y)*y)));
                hi[i]=std::min(y,upper(r-p+I(x)*x));
                if (lo[i]>hi[i]) return false;
                changed|=lo[i]!=x || hi[i]!=y;
            }
            if(!changed) break;
        }
        return true;
    }

    bool accept(const Point &l,const Point &r,int parity) const {
        I dp[8][8];
        for (auto &row:dp) std::fill(row,row+8,INF);
        dp[0][0]=0;
        for (int i=0;i<7;i++) {
            int x=root(I(7)*l[i]*l[i]),y=upper(I(7)*r[i]*r[i]);
            I two=INF,one=single(-y,-x),none=bare(x,y);
            if (x<=3*h+1) {
                int z=std::min(y,3*h+1);
                two=pair(x,z);
                one=std::min(one,single(x,z));
            }
            for(int j=t;j>=0;j--) for(int b=k;b>=0;b--) {
                I v=two==INF || dp[j][b]==INF ? INF : dp[j][b]+two;
                if (j && dp[j-1][b]!=INF) v=std::min(v,dp[j-1][b]+none);
                if (b && dp[j][b-1]!=INF) v=std::min(v,dp[j][b-1]+one);
                dp[j][b]=v;
            }
        }
        I total=dp[t][k];
        if(total==INF) return true;
        int low[128]={},high[128]={};
        for (int i=0;i<7;i++) for(int j=0;j<(1<<i);j++) {
            low[j+(1<<i)]=low[j]-r[i]; high[j+(1<<i)]=high[j]-l[i];
            low[j]+=l[i]; high[j]+=r[i];
        }
        I diff[64];
        int count=0;
        for(int j:words[parity]) {
            int x=std::max(low[j],-7*h),y=std::min(high[j],7*h);
            if (x>y) return true;
            I cost=lost(x,y);
            total+=cost;
            if(x<=3*h+1) diff[count++]=stay(x,std::min(3*h+1,y))-cost;
        }
        if(count<64-m) return true;
        if(count>64-m) std::nth_element(diff,diff+64-m,diff+count);
        for(int i=0;i<64-m;i++) total+=diff[i];
        // Only add the cap charge if the entire box is inside the open cap.
        if (I(l[0])*l[0]>I(5)*h*h) total+=charge;
        return total>target;
    }

    void visit(Point lo,Point hi,int parity) {
        if (failed) return;
        if (!tighten(lo,hi)) {++empty; return;}
        if (accept(lo,hi,parity)) {++accepted; return;}
        int i=0;
        for (int j=1;j<7;j++) if(hi[j]-lo[j]>hi[i]-lo[i]) i=j;
        if (hi[i]-lo[i]<=1) {
            ++failed;
            std::cerr<<"Unresolved "<<n<<' '<<m<<' '<<a<<' '<<t<<' '<<parity;
            for(int x:lo) std::cerr<<' '<<x;
            std::cerr<<std::endl;
            return;
        }
        int mid=(lo[i]+hi[i])/2;
        Point lower=hi;
        lower[i]=mid;
        visit(lo,lower,parity);
        lo[i]=mid;
        visit(lo,hi,parity);
    }

    bool run() {
        Point lo={},hi={};
        lo[0]=h;
        for(int i=0;i<7;i++) hi[i]=i<a-t ? upper(I(7)*h*h) : upper((I(3*h+1)*(3*h+1)+6)/7);
        visit(lo,hi,0);
        visit(lo,hi,1);
        std::cout<<n<<' '<<m<<' '<<a<<' '<<t<<' '<<target<<' '<<empty<<' '<<accepted;
        if (failed) std::cout<<" FAILED";
        std::cout<<std::endl;
        return !failed;
    }
};

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    int n=0,h=0;
    std::cin>>n>>h;
    check(std::cin.good() && n>0 && n<=100 && h>=8 && h<=32768);
    bool good=true;
    for (int i=0;i<n;i++) {
        Test test;
        test.read(h);
        good&=test.run();
    }
    std::cin>>std::ws;
    check(std::cin.eof());
    return good ? 0 : 1;
}
