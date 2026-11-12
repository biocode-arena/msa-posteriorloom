#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::array;
using std::string;
using std::vector;

struct Sequence { string header, letters; };
struct Profile {
    vector<int> ids;
    vector<string> rows;
};

struct PostEntry { int a, b; float p; };
static int library_n = 0;
static vector<vector<PostEntry>> posterior_library;
static vector<float> sequence_weights;

static constexpr int AA = 21;
static const char *AA_ORDER = "ARNDCQEGHILKMFPSTWYV";
static const int B62[20][20] = {
{ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0},
{-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3},
{-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3},
{-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3},
{ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1},
{-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2},
{-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2},
{ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3},
{-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3},
{-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3},
{-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1},
{-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2},
{-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1},
{-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1},
{-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2},
{ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2},
{ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0},
{-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3},
{-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1},
{ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4}
};

static char cap(char c) {
    unsigned char x=static_cast<unsigned char>(c);
    return (x>='a'&&x<='z')?char(x-'a'+'A'):char(x);
}

static int aa_index(char c) {
    c = cap(c);
    const char *p = std::find(AA_ORDER, AA_ORDER + 20, c);
    if (p != AA_ORDER + 20) return int(p - AA_ORDER);
    return 20;
}

static vector<Sequence> read_fasta(const string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open input: " + path);
    vector<Sequence> seqs;
    string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (!line.empty() && line[0] == '>') {
            seqs.push_back({line.substr(1), ""});
        } else {
            if (seqs.empty()) {
                if (line.find_first_not_of(" \t") != string::npos)
                    throw std::runtime_error("sequence data before FASTA header");
                continue;
            }
            for (unsigned char ch : line) {
                if (std::isspace(ch) || ch == '-' || ch == '.' || ch == '~' || ch == '+' || ch == '#') continue;
                seqs.back().letters.push_back(cap(ch));
            }
        }
    }
    if (seqs.empty()) throw std::runtime_error("empty FASTA input");
    for (const auto &s : seqs) if (s.letters.empty()) throw std::runtime_error("empty sequence: " + s.header);
    return seqs;
}

static void write_fasta(const string &path, const vector<Sequence> &seqs, const Profile &p) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("cannot open output: " + path);
    vector<const string*> row(seqs.size(), nullptr);
    for (size_t k = 0; k < p.ids.size(); ++k) row[p.ids[k]] = &p.rows[k];
    for (size_t i = 0; i < seqs.size(); ++i) {
        if (!row[i]) throw std::runtime_error("internal error: sequence lost");
        out << '>' << seqs[i].header << '\n';
        const string &r = *row[i];
        for (size_t j = 0; j < r.size(); j += 80) out << r.substr(j, 80) << '\n';
    }
}

// Six biochemical classes.  Trigram composition remains useful well below
// the identity range at which literal amino-acid k-mers disappear.
static int reduced(char c) {
    switch (cap(c)) {
        case 'A': case 'G': case 'S': case 'T': return 0;
        case 'D': case 'E': case 'N': case 'Q': return 1;
        case 'R': case 'K': case 'H': return 2;
        case 'I': case 'L': case 'M': case 'V': return 3;
        case 'F': case 'Y': case 'W': return 4;
        default: return 5;
    }
}

static vector<float> signature(const string &s) {
    // Two resolutions make the distance less brittle on short domains.
    vector<float> x(36 + 216, 0.0f);
    for (size_t i = 1; i < s.size(); ++i)
        x[reduced(s[i-1]) * 6 + reduced(s[i])] += 0.35f;
    for (size_t i = 2; i < s.size(); ++i) {
        int k = reduced(s[i-2]) * 36 + reduced(s[i-1]) * 6 + reduced(s[i]);
        x[36 + k] += 1.0f;
    }
    float z = 0;
    for (float v : x) z += v * v;
    z = std::sqrt(z);
    if (z > 0) for (float &v : x) v /= z;
    return x;
}

struct Col {
    array<float, AA> f{};
    float nongap = 0;
};

static vector<Col> columns(const Profile &p) {
    const size_t w = p.rows[0].size();
    vector<Col> c(w);
    float total=0;
    for(int id:p.ids) total += sequence_weights.empty()?1.0f:sequence_weights[id];
    for (size_t k=0;k<p.rows.size();++k) {
        const string &r=p.rows[k];
        float inv=(sequence_weights.empty()?1.0f:sequence_weights[p.ids[k]])/total;
        for (size_t j = 0; j < w; ++j) if (r[j] != '-') {
            int a = aa_index(r[j]);
            c[j].f[a] += inv;
            c[j].nongap += inv;
        }
    }
    return c;
}

static inline double lse2(double a, double b) {
    if (a < b) std::swap(a, b);
    if (b < -1e90) return a;
    return a + std::log1p(std::exp(b-a));
}
static inline double lse3(double a, double b, double c) {
    return lse2(lse2(a,b),c);
}
static vector<std::pair<int,int>> local_path(const string &a,const string &b) {
    int n=int(a.size()),m=int(b.size()),st=m+1;
    vector<int> hp(st),ep(st,-1000000),hc(st),ec(st),fc(st);
    vector<uint8_t> th(size_t(n+1)*st),te(size_t(n+1)*st),tf(size_t(n+1)*st);
    int best=0,bi=0,bj=0;
    for(int i=1;i<=n;++i) {
        hc[0]=0;ec[0]=-1000000;fc[0]=-1000000;
        for(int j=1;j<=m;++j) {
            size_t z=size_t(i)*st+j;
            int eo=hp[j]-10,ex=ep[j]-1;
            if(eo>=ex){ec[j]=eo;te[z]=0;}else{ec[j]=ex;te[z]=1;}
            int fo=hc[j-1]-10,fx=fc[j-1]-1;
            if(fo>=fx){fc[j]=fo;tf[z]=0;}else{fc[j]=fx;tf[z]=1;}
            int x=aa_index(a[i-1]),y=aa_index(b[j-1]);
            int sub=(x<20&&y<20)?B62[x][y]:-1;
            int diag=hp[j-1]+sub;
            hc[j]=0;th[z]=0;
            if(diag>hc[j]){hc[j]=diag;th[z]=1;}
            if(ec[j]>hc[j]){hc[j]=ec[j];th[z]=2;}
            if(fc[j]>hc[j]){hc[j]=fc[j];th[z]=3;}
            if(hc[j]>best){best=hc[j];bi=i;bj=j;}
        }
        hp.swap(hc);ep.swap(ec);
    }
    vector<std::pair<int,int>> out;
    int i=bi,j=bj,state=0;
    while(i>0&&j>0) {
        size_t z=size_t(i)*st+j;
        if(state==0) {
            uint8_t q=th[z];if(q==0)break;
            if(q==1){out.push_back({i-1,j-1});--i;--j;}
            else state=q-1;
        } else if(state==1) {uint8_t q=te[z];--i;state=q?1:0;}
        else {uint8_t q=tf[z];--j;state=q?2:0;}
    }
    return out;
}

// Posterior match probabilities from a compact global pair HMM.  Match
// emissions are normalized BLOSUM62 odds times standard amino-acid
// background frequencies.  Only useful posterior mass is retained.
static vector<PostEntry> pair_posterior(const string &a, const string &b) {
    static const double bg[20] = {
        .074,.052,.045,.054,.025,.034,.054,.074,.026,.068,
        .099,.058,.025,.047,.039,.057,.051,.013,.032,.073
    };
    static array<double,AA> lp;
    static double lq[AA][AA];
    static bool initialized = false;
    if (!initialized) {
        double z = 0;
        for (int x=0;x<20;++x) for(int y=0;y<20;++y)
            z += bg[x]*bg[y]*std::exp2(B62[x][y]/2.0);
        for (int x=0;x<20;++x) lp[x]=std::log(bg[x]);
        lp[20]=std::log(0.05);
        for (int x=0;x<AA;++x) for(int y=0;y<AA;++y) {
            if (x<20 && y<20) lq[x][y]=std::log(bg[x]*bg[y]*std::exp2(B62[x][y]/2.0)/z);
            else lq[x][y]=lp[x]+lp[y];
        }
        initialized = true;
    }
    constexpr double BAD=-1e100;
    const double lMM=std::log(.94), lMX=std::log(.03), lMY=std::log(.03);
    const double lXM=std::log(.25), lXX=std::log(.75);
    const double lYM=std::log(.25), lYY=std::log(.75);
    int n=int(a.size()), m=int(b.size()), st=m+1;
    vector<int> ai(n),bi(m);
    for(int i=0;i<n;++i) ai[i]=aa_index(a[i]);
    for(int j=0;j<m;++j) bi[j]=aa_index(b[j]);
    vector<double> fm_all(size_t(n+1)*st,BAD);
    vector<double> pm(st,BAD),px(st,BAD),py(st,BAD),cm(st,BAD),cx(st,BAD),cy(st,BAD);
    pm[0]=0; fm_all[0]=0;
    for(int i=0;i<=n;++i) {
        if(i>0) { std::fill(cm.begin(),cm.end(),BAD);std::fill(cx.begin(),cx.end(),BAD);std::fill(cy.begin(),cy.end(),BAD); }
        vector<double> &rm = i ? cm : pm, &rx = i ? cx : px, &ry = i ? cy : py;
        for(int j=0;j<=m;++j) {
            if(i==0 && j==0) continue;
            if(i>0 && j>0) rm[j]=lq[ai[i-1]][bi[j-1]]+lse3(pm[j-1]+lMM,px[j-1]+lXM,py[j-1]+lYM);
            if(i>0) rx[j]=lp[ai[i-1]]+lse2(pm[j]+lMX,px[j]+lXX);
            if(j>0) ry[j]=lp[bi[j-1]]+lse2(rm[j-1]+lMY,ry[j-1]+lYY);
            if(i>0) fm_all[size_t(i)*st+j]=rm[j];
        }
        if(i>0) {pm.swap(cm);px.swap(cx);py.swap(cy);}
    }
    double logz=lse3(pm[m],px[m],py[m]);
    vector<double> nm(st,BAD),nx(st,BAD),ny(st,BAD),rm(st,BAD),rx(st,BAD),ry(st,BAD);
    vector<PostEntry> out;
    out.reserve(size_t(n)*8);
    for(int i=n;i>=0;--i) {
        std::fill(rm.begin(),rm.end(),BAD);std::fill(rx.begin(),rx.end(),BAD);std::fill(ry.begin(),ry.end(),BAD);
        for(int j=m;j>=0;--j) {
            if(i==n && j==m) {rm[j]=rx[j]=ry[j]=0;}
            else {
                double mm=BAD,mx=BAD,my=BAD;
                if(i<n && j<m) mm=lMM+lq[ai[i]][bi[j]]+nm[j+1];
                if(i<n) mx=lMX+lp[ai[i]]+nx[j];
                if(j<m) my=lMY+lp[bi[j]]+ry[j+1];
                rm[j]=lse3(mm,mx,my);
                double xx=BAD,xm=BAD;
                if(i<n) xx=lXX+lp[ai[i]]+nx[j];
                if(i<n && j<m) xm=lXM+lq[ai[i]][bi[j]]+nm[j+1];
                rx[j]=lse2(xx,xm);
                double yy=BAD,ym=BAD;
                if(j<m) yy=lYY+lp[bi[j]]+ry[j+1];
                if(i<n && j<m) ym=lYM+lq[ai[i]][bi[j]]+nm[j+1];
                ry[j]=lse2(yy,ym);
            }
            if(i>0 && j>0) {
                double v=fm_all[size_t(i)*st+j]+rm[j]-logz;
                if(v>std::log(.01)) out.push_back({i-1,j-1,float(std::exp(v))});
            }
        }
        nm.swap(rm);nx.swap(rx);ny.swap(ry);
    }
    // A local Viterbi path is complementary evidence for families with long
    // non-homologous extensions. It is deliberately weaker than confident
    // posterior mass and is subsequently checked by consistency relaxation.
    std::unordered_map<int,float> combined;
    combined.reserve(out.size()*2);
    for(const auto &e:out) combined[e.a*m+e.b]=e.p;
    for(const auto &e:local_path(a,b)) {
        float &v=combined[e.first*m+e.second];
        if(v<0.55f)v=0.55f;
    }
    out.clear();out.reserve(combined.size());
    for(const auto &kv:combined) out.push_back({kv.first/m,kv.first%m,kv.second});
    return out;
}

static void relax_library_once(const vector<Sequence> &seqs) {
    const int n=int(seqs.size());
    vector<vector<PostEntry>> relaxed(size_t(n)*n);
    vector<std::pair<int,int>> targets;
    for(int x=0;x<n;++x) for(int y=x+1;y<n;++y)
        if(!posterior_library[size_t(x)*n+y].empty()) targets.push_back({x,y});
    #pragma omp parallel for schedule(dynamic,1)
    for(int ti=0;ti<int(targets.size());++ti) {
        int x=targets[ti].first,y=targets[ti].second;
        const auto &direct=posterior_library[size_t(x)*n+y];
        std::unordered_map<int,float> acc;
        acc.reserve(direct.size()*3);
        int ly=int(seqs[y].letters.size());
        for(const auto &e:direct) acc[e.a*ly+e.b] += 3.0f*e.p;
        int paths=0;
        for(int z=0;z<n;++z) if(z!=x && z!=y) {
            int x0=std::min(x,z),x1=std::max(x,z);
            int y0=std::min(y,z),y1=std::max(y,z);
            const auto &xz=posterior_library[size_t(x0)*n+x1];
            const auto &yz=posterior_library[size_t(y0)*n+y1];
            if(xz.empty() || yz.empty()) continue;
            ++paths;
            vector<vector<std::pair<int,float>>> left(seqs[z].letters.size()), right(seqs[z].letters.size());
            for(const auto &e:xz) {
                int px=(x<z)?e.a:e.b, pz=(x<z)?e.b:e.a;
                left[pz].push_back({px,e.p});
            }
            for(const auto &e:yz) {
                int py=(y<z)?e.a:e.b, pz=(y<z)?e.b:e.a;
                right[pz].push_back({py,e.p});
            }
            for(size_t k=0;k<left.size();++k) for(const auto &u:left[k]) for(const auto &v:right[k]) {
                float q=u.second*v.second;
                if(q>=0.0005f) acc[u.first*ly+v.first] += q;
            }
        }
        float inv=1.0f/(3+paths);
        auto &out=relaxed[size_t(x)*n+y]; out.reserve(acc.size());
        for(const auto &kv:acc) {
            float p=kv.second*inv;
            if(p>=0.01f) out.push_back({kv.first/ly,kv.first%ly,p});
        }
    }
    posterior_library.swap(relaxed);
}

static void build_library(const vector<Sequence> &seqs, const vector<vector<float>> &d) {
    const int n=int(seqs.size());
    library_n=n; posterior_library.clear(); posterior_library.resize(size_t(n)*n);
    vector<std::pair<int,int>> pairs;
    if(n<=40) {
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) pairs.push_back({i,j});
    } else {
        vector<uint8_t> chosen(size_t(n)*n,0);
        const int k=std::min(14,n-1);
        for(int i=0;i<n;++i) {
            vector<int> q;
            for(int j=0;j<n;++j) if(j!=i) q.push_back(j);
            std::partial_sort(q.begin(),q.begin()+k,q.end(),[&](int x,int y){return d[i][x]<d[i][y];});
            for(int z=0;z<k;++z) {int x=std::min(i,q[z]),y=std::max(i,q[z]);chosen[size_t(x)*n+y]=1;}
        }
        for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) if(chosen[size_t(i)*n+j]) pairs.push_back({i,j});
    }
    // Initialize the function-local emission cache before parallel calls.
    if(!pairs.empty()) {
        int i=pairs[0].first,j=pairs[0].second;
        posterior_library[size_t(i)*n+j]=pair_posterior(seqs[i].letters,seqs[j].letters);
    }
    #pragma omp parallel for schedule(dynamic,1)
    for(int z=1;z<int(pairs.size());++z) {
        int i=pairs[z].first,j=pairs[z].second;
        posterior_library[size_t(i)*n+j]=pair_posterior(seqs[i].letters,seqs[j].letters);
    }
    relax_library_once(seqs);
}

static Profile align_profiles(const Profile &a, const Profile &b) {
    const int n = int(a.rows[0].size()), m = int(b.rows[0].size());
    vector<Col> ca = columns(a), cb = columns(b);

    // Accumulate sparse residue-pair evidence directly into this pair of
    // profile coordinate systems. Each library pair is visited only at the
    // guide-tree node where its two leaves first meet.
    vector<float> evidence(size_t(n)*m,0.0f);
    float evidence_pairs=0;
    vector<vector<int>> amap(a.rows.size()), bmap(b.rows.size());
    for(size_t u=0;u<a.rows.size();++u) for(int c=0;c<n;++c) if(a.rows[u][c]!='-') amap[u].push_back(c);
    for(size_t v=0;v<b.rows.size();++v) for(int c=0;c<m;++c) if(b.rows[v][c]!='-') bmap[v].push_back(c);
    for(size_t u=0;u<a.ids.size();++u) for(size_t v=0;v<b.ids.size();++v) {
        int x=a.ids[u],y=b.ids[v]; bool flip=x>y;
        int lo=std::min(x,y),hi=std::max(x,y);
        const auto &lib=posterior_library[size_t(lo)*library_n+hi];
        if(lib.empty()) continue;
        float pair_weight=(sequence_weights.empty()?1.0f:sequence_weights[x]*sequence_weights[y]);
        evidence_pairs += pair_weight;
        for(const auto &e:lib) {
            int pa=flip?e.b:e.a, pb=flip?e.a:e.b;
            if(pa<int(amap[u].size()) && pb<int(bmap[v].size()))
                evidence[size_t(amap[u][pa])*m+bmap[v][pb]] += e.p*pair_weight;
        }
    }

    // For each right-hand column and residue, cache its BLOSUM expectation.
    vector<array<float, AA>> pssm(m);
    for (int j = 0; j < m; ++j) {
        for (int x = 0; x < 20; ++x) {
            float v = 0;
            for (int y = 0; y < 20; ++y) v += cb[j].f[y] * B62[x][y];
            pssm[j][x] = v;
        }
        pssm[j][20] = 0;
    }

    constexpr float NEG = -1.0e30f;
    constexpr float GO = -6.0f, GE = -0.50f, TG = -0.15f;
    const int stride = m + 1;
    const size_t cells = size_t(n + 1) * stride;
    vector<uint8_t> tm(cells), tx(cells), ty(cells);
    vector<float> pm(stride, NEG), px(stride, NEG), py(stride, NEG);
    vector<float> cm(stride, NEG), cx(stride, NEG), cy(stride, NEG);
    pm[0] = 0;
    // Terminal extensions are cheaper than internal gaps, but not entirely
    // free: a small cost prevents unrelated negative-scoring profiles from
    // evading all overlap by being placed end to end.
    for (int j = 1; j <= m; ++j) { py[j] = TG * j; ty[j] = 2; }

    auto arg3 = [](float x, float y, float z, uint8_t &which) {
        if (x >= y && x >= z) { which = 0; return x; }
        if (y >= z) { which = 1; return y; }
        which = 2; return z;
    };

    for (int i = 1; i <= n; ++i) {
        std::fill(cm.begin(), cm.end(), NEG);
        std::fill(cx.begin(), cx.end(), NEG);
        std::fill(cy.begin(), cy.end(), NEG);
        cx[0] = TG * i; tx[size_t(i)*stride] = 1;
        for (int j = 1; j <= m; ++j) {
            size_t z = size_t(i) * stride + j;
            float s = 0;
            for (int x = 0; x < 20; ++x) s += ca[i-1].f[x] * pssm[j-1][x];
            // Existing residue/gap pairs get a small cost. They carry real
            // topology, but must not swamp residue evidence in deep profiles.
            float rg = ca[i-1].nongap * (1-cb[j-1].nongap)
                     + cb[j-1].nongap * (1-ca[i-1].nongap);
            s -= 0.65f * rg;
            s += 0.50f * ca[i-1].nongap * cb[j-1].nongap;
            if(evidence_pairs) s += 18.0f * evidence[size_t(i-1)*m+j-1] / evidence_pairs;
            uint8_t q;
            cm[j] = arg3(pm[j-1], px[j-1], py[j-1], q) + s;
            tm[z] = q;

            float occa = std::max(0.15f, ca[i-1].nongap);
            float openx = (j == m) ? TG * occa : (GO + GE) * occa;
            float extx  = (j == m) ? TG * occa : GE * occa;
            float v0 = pm[j] + openx, v1 = px[j] + extx, v2 = py[j] + openx;
            cx[j] = arg3(v0, v1, v2, q); tx[z] = q;

            float occb = std::max(0.15f, cb[j-1].nongap);
            float openy = (i == n) ? TG * occb : (GO + GE) * occb;
            float exty  = (i == n) ? TG * occb : GE * occb;
            v0 = cm[j-1] + openy; v1 = cx[j-1] + openy; v2 = cy[j-1] + exty;
            cy[j] = arg3(v0, v1, v2, q); ty[z] = q;
        }
        pm.swap(cm); px.swap(cx); py.swap(cy);
    }
    uint8_t state;
    (void)arg3(pm[m], px[m], py[m], state);
    int i = n, j = m;
    string ops;
    ops.reserve(n + m);
    while (i || j) {
        if (i == 0) state = 2;
        else if (j == 0) state = 1;
        size_t z = size_t(i) * stride + j;
        uint8_t prev;
        if (state == 0) { prev = tm[z]; --i; --j; ops.push_back('M'); }
        else if (state == 1) { prev = tx[z]; --i; ops.push_back('X'); }
        else { prev = ty[z]; --j; ops.push_back('Y'); }
        state = prev;
    }
    std::reverse(ops.begin(), ops.end());

    Profile out;
    out.ids = a.ids;
    out.ids.insert(out.ids.end(), b.ids.begin(), b.ids.end());
    out.rows.resize(a.rows.size() + b.rows.size());
    size_t ia = 0, ib = 0;
    for (char op : ops) {
        if (op == 'M' || op == 'X') {
            for (size_t k = 0; k < a.rows.size(); ++k) out.rows[k].push_back(a.rows[k][ia]);
            ++ia;
        } else for (size_t k = 0; k < a.rows.size(); ++k) out.rows[k].push_back('-');
        if (op == 'M' || op == 'Y') {
            for (size_t k = 0; k < b.rows.size(); ++k) out.rows[a.rows.size()+k].push_back(b.rows[k][ib]);
            ++ib;
        } else for (size_t k = 0; k < b.rows.size(); ++k) out.rows[a.rows.size()+k].push_back('-');
    }
    return out;
}

static Profile project_profile(const Profile &p, const vector<uint8_t> &side, uint8_t wanted) {
    Profile q;
    for(size_t r=0;r<p.ids.size();++r) if(side[p.ids[r]]==wanted) {
        q.ids.push_back(p.ids[r]); q.rows.push_back(p.rows[r]);
    }
    int w=int(p.rows[0].size());
    vector<uint8_t> keep(w,0);
    for(const string &row:q.rows) for(int c=0;c<w;++c) if(row[c]!='-') keep[c]=1;
    for(string &row:q.rows) {
        string s; s.reserve(row.size());
        for(int c=0;c<w;++c) if(keep[c]) s.push_back(row[c]);
        row.swap(s);
    }
    return q;
}

static double posterior_objective(const Profile &p) {
    vector<vector<int>> map(library_n);
    for(size_t r=0;r<p.ids.size();++r)
        for(int c=0;c<int(p.rows[r].size());++c) if(p.rows[r][c]!='-') map[p.ids[r]].push_back(c);
    double score=0;
    for(int x=0;x<library_n;++x) for(int y=x+1;y<library_n;++y)
        for(const auto &e:posterior_library[size_t(x)*library_n+y])
            if(e.a<int(map[x].size()) && e.b<int(map[y].size()) && map[x][e.a]==map[y][e.b]) score+=e.p;
    return score;
}

static void refine(Profile &p, int sequence_count) {
    if(sequence_count<3) return;
    int rounds=sequence_count<=40 ? 20 : 8;
    double best=posterior_objective(p);
    uint32_t rng=0x9e3779b9u ^ uint32_t(sequence_count*2654435761u);
    for(int r=0;r<rounds;++r) {
        vector<uint8_t> side(sequence_count);
        int ones=0;
        for(int i=0;i<sequence_count;++i) {
            rng ^= rng<<13; rng ^= rng>>17; rng ^= rng<<5;
            side[i]=(rng>>31)&1; ones+=side[i];
        }
        if(ones==0 || ones==sequence_count) {side[r%sequence_count]=1;side[(r+1)%sequence_count]=0;}
        Profile a=project_profile(p,side,0), b=project_profile(p,side,1);
        Profile trial=align_profiles(a,b);
        double score=posterior_objective(trial);
        if(score>best+1e-5) {p=std::move(trial);best=score;}
    }
}

static Profile progressive(const vector<Sequence> &seqs) {
    const int count = int(seqs.size());
    vector<vector<float>> sig(count);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) sig[i] = signature(seqs[i].letters);
    vector<vector<float>> d(count, vector<float>(count));
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) for (int j = i+1; j < count; ++j) {
        float dot = std::inner_product(sig[i].begin(), sig[i].end(), sig[j].begin(), 0.0f);
        float lr = float(std::min(seqs[i].letters.size(), seqs[j].letters.size())) /
                   float(std::max(seqs[i].letters.size(), seqs[j].letters.size()));
        d[i][j] = d[j][i] = 1.0f - dot * (0.80f + 0.20f * lr);
    }
    vector<vector<float>> posterior_d=d;
    build_library(seqs,d);
    // Posterior-weighted identity is a more direct evolutionary distance
    // than composition once pair evidence is available.
    for(int i=0;i<count;++i) for(int j=i+1;j<count;++j) {
        const auto &lib=posterior_library[size_t(i)*count+j];
        if(lib.empty()) continue;
        double mass=0,same=0;
        for(const auto &e:lib) {mass+=e.p;if(seqs[i].letters[e.a]==seqs[j].letters[e.b])same+=e.p;}
        if(mass>1) {
            posterior_d[i][j]=posterior_d[j][i]=float(1.0-same/mass);
            d[i][j]=d[j][i]=0.6f*d[i][j]+0.4f*posterior_d[i][j];
        }
    }
    sequence_weights.assign(count,1.0f);
    for(int i=0;i<count;++i) {
        double density=0;
        for(int j=0;j<count;++j) density += std::exp(-0.5*d[i][j]*d[i][j]/(.15*.15));
        sequence_weights[i]=float(1.0/density);
    }
    float weight_sum=std::accumulate(sequence_weights.begin(),sequence_weights.end(),0.0f);
    for(float &w:sequence_weights) w*=count/weight_sum;
    auto build_tree = [&](const vector<vector<float>> &dist) {
        vector<Profile> active;
        vector<vector<int>> leaves;
        for (int i = 0; i < count; ++i) {active.push_back({{i},{seqs[i].letters}});leaves.push_back({i});}
        // Average-linkage guide tree. Recomputing cluster distance is cheap
        // for n<=142 and avoids a large mutable distance structure.
        while (active.size() > 1) {
            int bi=0,bj=1;float best=std::numeric_limits<float>::infinity();
            for(int i=0;i<int(active.size());++i) for(int j=i+1;j<int(active.size());++j) {
                float x=0;for(int u:leaves[i])for(int v:leaves[j])x+=dist[u][v];
                x/=float(leaves[i].size()*leaves[j].size());
                if(x<best){best=x;bi=i;bj=j;}
            }
            Profile merged=align_profiles(active[bi],active[bj]);
            vector<int> ml=leaves[bi];ml.insert(ml.end(),leaves[bj].begin(),leaves[bj].end());
            active[bi]=std::move(merged);leaves[bi]=std::move(ml);
            active.erase(active.begin()+bj);leaves.erase(leaves.begin()+bj);
        }
        return std::move(active[0]);
    };
    Profile best_profile=build_tree(d);
    refine(best_profile,count);
    return best_profile;
}

int main(int argc, char **argv) {
    try {
        if (argc != 4) throw std::runtime_error("usage: protea <in.fasta> <out.afa> <threads>");
        int threads = std::max(1, std::stoi(argv[3]));
        #ifdef _OPENMP
        omp_set_num_threads(threads);
        #endif
        vector<Sequence> seqs = read_fasta(argv[1]);
        Profile p = progressive(seqs);
        write_fasta(argv[2], seqs, p);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "protea: " << e.what() << '\n';
        return 1;
    }
}
