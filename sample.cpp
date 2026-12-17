// Canonical sign. All input from stdin is supplied by run.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <vector>
using namespace std;
static void check(bool ok,const char *what){ if(!ok) throw runtime_error(what); }

template<int n> struct Mat {
    double a[n][n];
    double* operator[](int i){ return a[i]; }
    const double* operator[](int i) const { return a[i]; }
    static Mat id(){ Mat b={}; for(int i=0;i<n;i++) b[i][i]=1; return b; }
    Mat t() const {
        Mat b;
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) b[i][j]=a[j][i];
        return b;
    }
    Mat operator*(const Mat& b) const {
        Mat c={};
        for(int i=0;i<n;i++) for(int k=0;k<n;k++)
            for(int j=0;j<n;j++) c[i][j]+=a[i][k]*b[k][j];
        return c;
    }
};

// Coefficient of det(1+z A) by pivoted similarity to upper Hessenberg,
// followed by the determinant recurrence for leading principal sections.
template<int n> double coeff(Mat<n> a){
    constexpr int k=n/3;
    for(int j=0;j<n-2;j++){
        int r=j+1;
        for(int i=j+2;i<n;i++) if(abs(a[i][j])>abs(a[r][j])) r=i;
        if(a[r][j]==0) continue;
        if(r!=j+1){
            for(int i=0;i<n;i++) swap(a[r][i],a[j+1][i]);
            for(int i=0;i<n;i++) swap(a[i][r],a[i][j+1]);
        }
        for(int i=j+2;i<n;i++){
            double f=a[i][j]/a[j+1][j];
            for(int s=j+1;s<n;s++) a[i][s]-=f*a[j+1][s];
            for(int s=0;s<n;s++) a[s][j+1]+=f*a[s][i];
        }
    }
    double c[n+1][k+1]={};
    c[0][0]=1;
    for(int j=0;j<n;j++){
        for(int d=0;d<=k;d++) c[j+1][d]=c[j][d];
        double p=1;
        for(int i=j;i>=0 && j-i<k;i--){
            double z=p*a[i][j];
            for(int d=j-i+1;d<=k;d++) c[j+1][d]+=z*c[i][d-j+i-1];
            if(i>0) p*=-a[i][i-1];
        }
    }
    return c[n][k];
}

// Complete-pivot LDU with permutations absorbed into left and right.
// Separate scales are retained in both halves until they are joined.
template<int n> struct Frame {
    Mat<n> l=Mat<n>::id(),r=Mat<n>::id();
    double d[n];
    Frame(){ fill(d,d+n,1.); }
    void factor(Mat<n> a){
        int p[n],q[n];
        iota(p,p+n,0); iota(q,q+n,0);
        for(int k=0;k<n;k++){
            int x=k,y=k;
            double best=0;
            for(int i=k;i<n;i++) for(int j=k;j<n;j++)
                if(abs(a[i][j])>best){ x=i; y=j; best=abs(a[i][j]); }
            if(x!=k){
                for(int j=0;j<n;j++) swap(a[k][j],a[x][j]);
                swap(p[k],p[x]);
            }
            if(y!=k){
                for(int i=0;i<n;i++) swap(a[i][k],a[i][y]);
                swap(q[k],q[y]);
            }
            d[k]=a[k][k];
            if(d[k]==0) continue;
            for(int i=k+1;i<n;i++){
                double f=a[i][k]/=d[k];
                for(int j=k+1;j<n;j++) a[i][j]-=f*a[k][j];
            }
            for(int i=k+1;i<n;i++) a[k][i]/=d[k];
        }
        for(int i=0;i<n;i++) for(int j=0;j<n;j++){
            l[p[i]][j]=(i>j?a[i][j]:i==j);
            r[i][q[j]]=(i<j?a[i][j]:i==j);
        }
    }
    // Apply a new block on the left
    Frame apply(const Mat<n>& b) const {
        Frame out;
        auto a=b*l;
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) a[i][j]*=d[j];
        out.factor(a);
        out.r=out.r*r;
        return out;
    }
    double trace() const {
        auto a=r*l;
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) a[i][j]*=d[i];
        return coeff(a);
    }
    double join(const Mat<n>& b,const Frame& after,const Mat<n>& middle) const {
        auto a=after.l.t()*(b*l);
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) a[i][j]*=after.d[i]*d[j];
        Frame out;
        out.factor(a);
        out.r=out.r*middle;
        return out.trace();
    }
};
struct Kick {double t; int i; double x;};
template<int n> struct Sampler {
    using M=Mat<n>;
    using F=Frame<n>;
    using V=array<double,n>;
    using Path=array<M,2>;
    using Pair=array<F,2>;
    struct Window{
        V sum{};
        vector<Kick> events;
        vector<V> grid;
        // Intermediate CT factors, kept only in crowded windows.
        vector<Path> pieces;
        Path a;
        double sq=0;
        F before_last(F frame,int s) const {
            for(const auto& p:pieces) frame=frame.apply(p[s]);
            return frame;
        }
        F append(F frame,int s) const {
            return before_last(frame,s).apply(a[s]);
        }
        F prepend(F frame,int s) const {
            frame=frame.apply(a[s].t());
            for(auto i=pieces.rbegin();i!=pieces.rend();++i) frame=frame.apply((*i)[s].t());
            return frame;
        }
    };
    struct Weight {
        int sign;
        double logw;
    };
    int windows,steps,swaps;
    double u,len,delta,base;
    mt19937_64 rng;
    normal_distribution<double> gauss;
    double unif(){return generate_canonical<double,53>(rng);}
    M axes;
    V levels;
    Path hop;
    vector<Window> path;
    vector<Pair> tail;
    V total{};
    Weight weight;
    double worst=0;
    int move=0,exchange=0,neg=0,entries=0,streak=0,longest=0;
    Sampler(int w,int s,double U,uint64_t seed,int swaps_):
        windows(w),steps(s),swaps(swaps_),u(U),len(3./w),
        delta(u*len/max(steps,1)),base(.25*len*u/(cosh(u)-1)),rng(seed),
        path(w),tail(w+1){
        for(double& x:levels) cin>>x;
        for(auto& row:axes.a) for(double& x:row) cin>>x;
        for(M& a:hop) for(auto& row:a.a) for(double& x:row) cin>>x;
        check(bool(cin),"missing spectral factors");
    }
    // Grid product in site basis, CT product in kinetic eigenbasis.
    void build(Window& b){
        b.pieces.clear();
        for(int s=0;s<2;s++){
            auto& a=b.a[s];
            a=M::id();
            if(steps){
                for(const auto& v:b.grid){
                    a=hop[s]*a;
                    for(int i=0;i<n;i++){
                        double y=exp(v[i]);
                        for(double& z:a.a[i]) z*=y;
                    }
                }
            }else{
                double last=0;
                auto free=[&](double t){
                    for(int i=0;i<n;i++){
                        double y=exp((s?1:-1)*(t-last)*levels[i]);
                        for(double& z:a.a[i]) z*=y;
                    }
                    last=t;
                };
                int positive=0,negative=0,piece=0;
                for(auto k:b.events){
                    if(positive>=2 || negative>=4){
                        if(!s) b.pieces.emplace_back();
                        b.pieces[piece++][s]=a;
                        a=M::id();
                        positive=negative=0;
                    }
                    (k.x>0?positive:negative)++;
                    free(k.t);
                    const double* v=axes[k.i];
                    double row[n]={};
                    for(int i=0;i<n;i++) for(int j=0;j<n;j++) row[j]+=v[i]*a[i][j];
                    double z=expm1(k.x);
                    for(int i=0;i<n;i++) for(int j=0;j<n;j++) a[i][j]+=z*v[i]*row[j];
                }
                free(len);
            }
        }
    }
    // Given the complement of a window, use one fixed proposal for old/new.
    // Return log q(new)/q(old) relative to the bare law including the
    // particle-hole scalar exp(-sum x).
    double propose(Window& b,const Window& old,bool initial){
        b.sum.fill(0); b.sq=0;
        b.grid.resize(steps); b.events.clear();
        double correction=0;
        for(int i=0;i<n;i++){
            double f=initial ? -1./3 : .75*tanh(.42*(total[i]-old.sum[i])-.35)-.10;
            if(steps){
                for(auto& row:b.grid){
                    row[i]=delta*f+sqrt(delta)*gauss(rng);
                    b.sum[i]+=row[i]; b.sq+=row[i]*row[i];
                }
                correction+=(1+f)*(b.sum[i]-old.sum[i]);
            }else{
                // Approximate three-way spin occupation mixture with full support.
                double m=.72+.23*abs(f);
                for(int sign:{-1,1}){
                    double x=sign*u;
                    double rate=1-m+.5*((m+f)*exp(x)+(m-f)*exp(-x));
                    int count=poisson_distribution<int>(base*rate)(rng);
                    for(int j=0;j<count;j++) b.events.push_back({len*unif(),i,x});
                    b.sum[i]+=count*x;
                    for(auto k:old.events) if(k.i==i && k.x==x) count--;
                    correction+=count*(log(rate)+x);
                }
            }
        }
        sort(b.events.begin(),b.events.end(),[](Kick a,Kick b){return a.t<b.t;});
        build(b);
        return correction;
    }
    Weight combine(double x,double y){
        check(isfinite(x)&&isfinite(y),"invalid trace");
        return {signbit(x)==signbit(y)?1:-1,log(abs(x))+log(abs(y))};
    }
    Weight full(const vector<Window>& history){
        Pair left;
        for(const auto& b:history) for(int s=0;s<2;s++) left[s]=b.append(left[s],s);
        return combine(left[0].trace(),left[1].trace());
    }
    void init(int start){
        for(auto& b:path){
            Window zero;
            if(start==0){
                b.grid.resize(steps);
                build(b);
            }else propose(b,zero,true);
            for(int i=0;i<n;i++) total[i]+=b.sum[i];
        }
        weight=full(path);
        check(isfinite(weight.logw),"zero starting trace");
    }
    void swap_sites(){
        int i=rng()%n, j=(i/3)*3+(i+1+rng()%2)%3;
        if(n>3 && unif()<.3) j=(i+3)%n;
        int start=rng()%windows;
        int length=unif()<.4?windows:1+rng()%windows;
        auto alt=path;
        double change=0;
        for(int t=0;t<length;t++){
            auto& b=alt[(start+t)%windows];
            change+=b.sum[j]-b.sum[i];
            swap(b.sum[i],b.sum[j]);
            for(auto& g:b.grid) swap(g[i],g[j]);
            for(auto& k:b.events) k.i=(k.i==i?j:k.i==j?i:k.i);
            build(b);
        }
        Weight z=full(alt);
        if(log(unif())<z.logw-weight.logw){
            path.swap(alt); total[i]+=change; total[j]-=change; weight=z; exchange++;
        }
    }
    void sweep(){
        total.fill(0);
        for(const auto& b:path) for(int i=0;i<n;i++) total[i]+=b.sum[i];
        for(int j=0;j<swaps;j++) swap_sites();
        for(int t=windows-1;t>=1;t--)
            for(int s=0;s<2;s++)
                tail[t][s]=path[t].prepend(tail[t+1][s],s);
        Pair left;
        Window b;
        for(int t=0;t<windows;t++){
            Window& now=path[t];
            const auto& post=tail[t+1];
            double corr=propose(b,now,false);
            double z[2];
            for(int s=0;s<2;s++){
                auto pre=b.before_last(left[s],s);
                z[s]=pre.join(b.a[s],post[s],pre.r*post[s].r.t());
            }
            auto next=combine(z[0],z[1]);
            if(log(unif())<next.logw-weight.logw-corr){
                for(int i=0;i<n;i++) total[i]+=b.sum[i]-now.sum[i];
                weight=next; swap(now,b); move++;
            }
            for(int s=0;s<2;s++) left[s]=now.append(left[s],s);
            if(weight.sign<0){
                if(!streak) entries++;
                neg++; streak++; longest=max(longest,streak);
            }else streak=0;
        }
        auto alt=combine(left[0].trace(),left[1].trace());
        double err=abs(alt.logw-weight.logw);
        check(alt.sign==weight.sign && err<1.e-6,"inconsistent end-of-sweep projection");
        worst=max(worst,err);
        weight=alt;
    }
    // Block sums. Diagnostics except sign are measured once per sweep.
    void block(int size){
        move=exchange=neg=entries=longest=0;
        double sign=0,raw=0,signed_raw=0,field=0,field2=0,pin=0,signed_field=0;
        for(int j=0;j<size;j++){
            sweep();
            double v=0,h=0;
            for(const auto& b:path) v+=(steps?b.sq/delta:b.events.size());
            for(double x:total){ h+=x; pin+=x*x; }
            field+=h; field2+=h*h;
            signed_field+=h*weight.sign;
            raw+=v; signed_raw+=v*weight.sign;
            sign+=weight.sign;
        }
        cout<<neg<<' '<<entries<<' '<<longest<<' '<<move<<' '<<exchange<<' '
            <<sign<<' '<<raw<<' '<<signed_raw<<' '<<field<<' '<<field2<<' '<<pin<<' '<<worst
            <<' '<<signed_field<<'\n';
    }
};

template<int n> void run(){
    int windows,steps,start,warm,blocks,size,swaps,validate;
    uint64_t seed;
    double u;
    cin>>windows>>steps>>u>>seed>>start>>warm>>blocks>>size>>swaps>>validate;
    Sampler<n> chain(windows,steps,u,seed,swaps);
    cout<<setprecision(17);
    chain.init(start);
    if(validate){
        for(int b=0;b<blocks;b++){
            chain.sweep();
            cout<<chain.weight.sign<<' '<<chain.weight.logw<<' '<<chain.worst;
            for(const auto& w:chain.path){
                if(steps){for(const auto& v:w.grid) for(double x:v) cout<<' '<<x;}
                else {
                    cout<<' '<<w.events.size();
                    for(auto k:w.events) cout<<' '<<k.t<<' '<<k.i<<' '<<k.x;
                }
            }
            cout<<'\n';
        }
        return;
    }
    for(int b=0;b<warm;b++) chain.sweep();
    chain.streak=0;
    for(int b=0;b<blocks;b++) chain.block(size);
}

int main(){
    try{
        int cells;
        cin>>cells;
        switch(cells){
            case 1: run<3>(); break;
            case 2: run<6>(); break;
            case 3: run<9>(); break;
            case 4: run<12>(); break;
            case 6: run<18>(); break;
            case 8: run<24>(); break;
            default: throw runtime_error("unsupported volume");
        }
    } catch(const exception& e){
        cerr<<e.what()<<'\n'; return 1;
    }
}
