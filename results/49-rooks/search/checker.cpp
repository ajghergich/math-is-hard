#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = uint64_t;
using Wide = __uint128_t;
using Clock = std::chrono::steady_clock;
constexpr int sideLimit = 49;
constexpr int offset = sideLimit-1;
constexpr int qLimit = 2*offset*offset;
static volatile std::sig_atomic_t stopping = 0;
static void stop_requested(int) { stopping = 1; }
static Word bit(int i) { return Word(1) << i; }
static int pop(Word w) { return __builtin_popcountll(w); }
static int first(Word w) { return __builtin_ctzll(w); }
static int first_wide(Wide w) {
    return Word(w) ? first(Word(w)) : 64+first(Word(w >> 64));
}
static Word reverse_bits(Word x) {
#if defined(__clang__)
    return __builtin_bitreverse64(x);
#else
    x = ((x & 0x5555555555555555ULL)<<1) | ((x>>1)&0x5555555555555555ULL);
    x = ((x & 0x3333333333333333ULL)<<2) | ((x>>2)&0x3333333333333333ULL);
    x = ((x & 0x0f0f0f0f0f0f0f0fULL)<<4) | ((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    return __builtin_bswap64(x);
#endif
}
static int square(int x) { return x*x; }
struct Point { int x,y; };
struct Pin { int g,t; };
static std::vector<Pin> partition(int n) {
    std::vector<Pin> pins;
    for (int g=1;g<n;++g) {
        for (int t=g-n+1;t<n;++t) {
            if (t==0 || t==g || (n%2 && 2*t>g)) continue;
            pins.push_back({g,t});
        }
    }
    return pins;
}

// Can the path sizes for row step a fit exactly in the paths for column step b?
static bool path_packing(int n,int a,int b) {
    const int u=n/a, longPaths=n%a;
    Word counts=1;
    for (int i=0;i<b;++i) {
        const int size=(n-1-i)/b+1;
        Word next=0;
        for (int h=0;h*(u+1)<=size && h<=longPaths;++h)
            if ((size-h*(u+1))%u==0) next |= counts << h;
        counts=next & (bit(longPaths+1)-1);
    }
    return (counts & bit(longPaths))!=0;
}
struct Length {
    Word legs=0, shortLegs=0, alone=0;
    std::vector<std::pair<int,int>> directions;
};
struct CoverTable {
    int start, width;
    unsigned mask;
    std::vector<unsigned char> cost;
    CoverTable(int a,int len,const std::vector<Length>& geom) :
        start(a),width(len),mask((1u<<len)-1),cost(1u<<len) {
        std::vector<std::vector<unsigned>> byBit(len);
        for (const Length& q:geom) {
            unsigned s=(q.shortLegs >> a)&mask;
            for (unsigned w=s;w;w&=w-1) byBit[first(w)].push_back(s);
        }
        for (auto& choices:byBit) {
            std::sort(choices.begin(),choices.end(),std::greater<unsigned>());
            choices.erase(std::unique(choices.begin(),choices.end()),choices.end());
            std::vector<unsigned> maximal;
            for (unsigned s:choices) {
                bool contained=false;
                for (unsigned other:maximal) if ((s&other)==s) { contained=true; break; }
                if (!contained) maximal.push_back(s);
            }
            choices.swap(maximal);
        }
        for (unsigned m=1;m<=mask;++m) {
            unsigned best=len;
            for (unsigned cover:byBit[first(m)])
                best=std::min(best,1u+cost[m & ~cover]);
            cost[m]=best;
        }
    }
    int value(Word needed) const { return cost[(needed>>start)&mask]; }
};
struct Group { Word mask; int quota; };
struct Cut { std::vector<int> lower, upper; std::vector<Group> highPacking; };
struct Geometry {
    int n;
    std::vector<Length> q;
    std::vector<CoverTable> tables;
    std::vector<Cut> cuts;
    std::vector<Group> creditGroups, shortGroups;
    Word allNewPartner[sideLimit][sideLimit]{};
    // Relative perpendicular-bisector coordinate, or 127 if outside possible span.
    int8_t middle[2*offset+1][2*offset+1][2*offset+1]{};

    explicit Geometry(int size):n(size),q(2*square(n-1)+1) {
        for (int a=1;a<n;++a) for (int b=1;b<n;++b) {
            auto& length=q[square(a)+square(b)];
            length.directions.emplace_back(a,b);
            length.legs |= bit(a);
            if (b<=std::max(a,n/2)) length.shortLegs |= bit(a);
            if (path_packing(n,a,b)) length.alone |= bit(a);
        }
        for (const auto& l:q) for (auto [d,e]:l.directions) {
            for (Word w=l.shortLegs;w;w&=w-1) allNewPartner[first(w)][d] |= bit(e);
        }
        for (int u=1-n;u<n;++u) for (int v=1-n;v<n;++v) if (v) {
            for (int h=1-n;h<n;++h) {
                const int num=square(u)+square(v)-2*u*h, den=2*v;
                int delta=127;
                if (num%den==0 && std::abs(num/den)<n) delta=num/den;
                middle[u+offset][v+offset][h+offset]=static_cast<int8_t>(delta);
            }
        }
        // All table entries are computed here from the board size.
        for (int k=n/2;k>=1;k-=4) {
            int high=1;
            while (high<n && square(high)+1<=square(k)+square(n/2)) ++high;
            cuts.push_back({windows(1,k),windows(high,n-1),
                            n-high>15 ? groups(false,1,4,high) : std::vector<Group>{}});
        }
        cuts.push_back({{},windows(1,n-1),{}});
        shortGroups=groups(false,1,7);
        auto two=groups(false,2,7);
        shortGroups.insert(shortGroups.end(),two.begin(),two.end());
        creditGroups=groups(true,4,8);
    }
    int table_index(int a,int len) {
        for (int i=0;i<(int)tables.size();++i)
            if (tables[i].start==a && tables[i].width==len) return i;
        tables.emplace_back(a,len,q);
        return int(tables.size())-1;
    }
    std::vector<int> windows(int lo,int hi) {
        if (lo>hi) return {};
        int width=std::min(15,hi-lo+1);
        std::vector<int> result;
        for (int i=lo;;i=std::min(i+7,hi-width+1)) {
            result.push_back(table_index(i,width));
            if (i==hi-width+1) break;
        }
        return result;
    }
    // Select small collections of independent lower bounds. Every mask is checked
    // against every possible length below, independently of the ordering heuristic.
    std::vector<Group> groups(bool weighted,int quota,int keep,int minimum=1) const {
        std::vector<int> order;
        for (int d=minimum;d<n;++d) order.push_back(d);
        std::vector<Word> options;
        std::mt19937 random(621804u+quota);
        for (int sample=0;sample<75;++sample) {
            if (sample==1) std::reverse(order.begin(),order.end());
            if (sample>1) std::shuffle(order.begin(),order.end(),random);
            Word chosen=0;
            for (int d:order) {
                Word trial=chosen|bit(d);
                bool ok=true;
                for (int e=1;e<n && ok;++e) {
                    const Length& l=q[square(d)+square(e)];
                    int fee=weighted ? pop(trial&l.legs)+pop(trial&l.alone)
                                     : pop(trial&l.shortLegs);
                    ok=fee<=quota;
                }
                if (ok) chosen=trial;
            }
            options.push_back(chosen);
        }
        std::sort(options.begin(),options.end(),[](Word a,Word b){
            if (pop(a)!=pop(b)) return pop(a)>pop(b);
            return a<b;
        });
        options.erase(std::unique(options.begin(),options.end()),options.end());
        std::vector<Group> result;
        while (!options.empty() && (int)result.size()<keep) {
            int best=-1,bestScore=-100000;
            for (int i=0;i<(int)options.size();++i) {
                int diversity=n;
                for (Group old:result) diversity=std::min(diversity,pop(old.mask^options[i]));
                int score=4*pop(options[i])+diversity;
                if (score>bestScore) { best=i; bestScore=score; }
            }
            Word mask=options[best];
            for (const Length& l:q) {
                int fee=weighted ? pop(mask&l.legs)+pop(mask&l.alone) : pop(mask&l.shortLegs);
                if (fee>quota) throw std::logic_error("invalid group");
            }
            result.push_back({mask,quota});
            options.erase(options.begin()+best);
        }
        return result;
    }
};
struct Summary {
    Word legs=0,shortLegs=0,twoCredits=0;
    void include(const Length& q) {
        twoCredits |= q.alone | (legs&q.legs);
        legs |= q.legs;
        shortLegs |= q.shortLegs;
    }
};
enum Outcome { Absent, Found, Interrupted };
struct Axis { bool row; int target; };
class Search {
    const Geometry& geom;
    const int n,cap;
    const Word board;
    Clock::time_point deadline;
    uint64_t visits=0;
    std::array<Point,sideLimit> placed{};
    std::array<unsigned char,qLimit+1> active{};
    std::array<int,qLimit+1> stack{};
    int depth=0,used=0;
    std::array<Word,sideLimit> partners{};
    std::vector<int> fixed;
    int fixed_column_row(int y) const {
        return int(std::find(fixed.begin(),fixed.end(),y)-fixed.begin());
    }
    bool impossible(const Summary& s) const {
        int left=cap-used;
        Word need=~s.shortLegs;
        for (Group h:geom.shortGroups)
            if (pop(need&h.mask)>h.quota*left) return true;
        for (Group h:geom.creditGroups)
            if (pop(h.mask&~s.legs)+pop(h.mask&~s.twoCredits)>h.quota*left) return true;
        for (const Cut& cut:geom.cuts) {
            int low=0,high=0;
            for (int t:cut.lower) low=std::max(low,geom.tables[t].value(need));
            for (int t:cut.upper) high=std::max(high,geom.tables[t].value(need));
            if (low+high>left) return true;
            for (Group group:cut.highPacking)
                if (low+pop(need&group.mask)>left) return true;
        }
        return false;
    }
    void switch_partners(int before,int after) {
        for (int i=before;i<after;++i)
            for (auto [d,e]:geom.q[stack[i]].directions) partners[d] ^= bit(e);
    }
    Outcome add(Point p,int ymin,int ymax,Word rows,Wide columns,Summary state) {
        const int saved=used;
        bool within=true;
        for (int i=0;i<depth;++i) {
            const int q=square(p.x-placed[i].x)+square(p.y-placed[i].y);
            if (active[q]) continue;
            stack[used++]=q;
            active[q]=1;
            if (used>cap) { within=false; break; }
            state.include(geom.q[q]);
        }
        Outcome result=Absent;
        if (within && (depth<4 || !impossible(state))) {
            switch_partners(saved,used);
            placed[depth++]=p;
            result=descend(std::min(ymin,p.y),std::max(ymax,p.y),
                           rows|bit(p.x),columns|(Wide(1)<<(p.y+offset)),state);
            --depth;
            switch_partners(saved,used);
        }
        while (used>saved) active[stack[--used]]=0;
        return result;
    }
    // Pick a mandatory row or column with the fewest old-distance-compatible
    // anchors. Count scores on 98 items in parallel, then minimize lexicographically.
    Axis next_axis(int ymin,int ymax,Word rows,Wide columns,const Summary& state) const {
        if (depth==3) return {true,1};
        if (depth==4) return {true,n-2};
        Word unfilledRows=board&~rows;
        Word internal=(bit(ymax-ymin+1)-1) & ~Word(columns>>(ymin+offset));
        Wide possible=unfilledRows | (Wide(internal)<<64);
        int bits=0;
        while ((1<<bits)<=depth) ++bits;
        Wide sums[6]={};
        Word up=state.legs, down=reverse_bits(up);
        for (int i=0;i<depth;++i) {
            Point p=placed[i];
            int u=p.x,v=p.y-ymin;
            Word compatibleRow=(up<<u) | (down>>(63-u));
            Word compatibleCol=(up<<v) | (down>>(63-v));
            Wide increment=compatibleRow | (Wide(compatibleCol)<<64);
            for (int b=0;b<bits && increment;++b) {
                Wide carry=sums[b]&increment;
                sums[b]^=increment;
                increment=carry;
            }
        }
        for (int b=bits-1;b>=0;--b) {
            Wide fewer=possible & ~sums[b];
            if (fewer) possible=fewer;
        }
        if (Word(possible>>64)) return {false,ymin+first(Word(possible>>64))};
        return {true,first(Word(possible))};
    }
    Wide candidates(Axis axis,int lo,int hi,Wide occupied,const Summary& state) const {
        Wide available=((Wide(1)<<(hi-lo+1))-1)&~occupied;
        const int spare=cap-used;
        if (spare>depth) return available;
        const int needed=std::min(depth,spare+1);
        // Keep the anchors with no known leg first, saving old-distance work.
        std::array<int,sideLimit> a{},v{},h{},order{};
        int left=0,right=depth;
        for (int i=0;i<depth;++i) {
            a[i]=axis.row?placed[i].x:placed[i].y;
            v[i]=axis.row?placed[i].y:placed[i].x;
            h[i]=axis.target-a[i];
            if (partners[std::abs(h[i])]==0) order[left++]=i;
            else order[--right]=i;
        }
        Wide allowed=0;
        for (int i=0;i<needed;++i) {
            int j=order[i], center=v[j]-lo;
            Word leg=partners[std::abs(h[j])];
            // The current anchors are always between lo and lo+n-1.
            allowed |= (Wide(leg)<<center) | (reverse_bits(leg)>>(63-center));
            for (int k=0;k<i;++k) {
                int t=order[k];
                int delta=geom.middle[a[t]-a[j]+offset][v[t]-v[j]+offset][h[j]+offset];
                int loc=center+delta;
                if (delta!=127 && loc>=0 && loc<=hi-lo) allowed |= Wide(1)<<loc;
            }
        }
        if (spare==depth) {
            // With k distinct fresh distances, the palette is now full. Every old
            // unmet short-partner requirement must be met by one of those distances.
            Wide fresh=available & ~allowed;
            Word missing=board & ~Word(1) & ~state.shortLegs;
            for (int checks=0;fresh && missing && checks<5;++checks) {
                int required=63-__builtin_clzll(missing);
                missing &= ~bit(required);
                Wide satisfying=0;
                for (int i=0;i<depth;++i) {
                    int center=v[i]-lo;
                    Word leg=geom.allNewPartner[required][std::abs(h[i])];
                    satisfying |= (Wide(leg)<<center) | (reverse_bits(leg)>>(63-center));
                }
                fresh &= satisfying;
            }
            allowed |= fresh;
        }
        return available&allowed;
    }
    Outcome descend(int ymin,int ymax,Word rows,Wide columns,const Summary& state) {
        // Testing nodes that survive pruning bounds the interval between checks.
        if ((++visits&63)==0 && expired()) return Interrupted;
        if (depth==n) {
            std::vector<int> literal(n);
            for (int i=0;i<n;++i) literal[placed[i].x]=placed[i].y-ymin;
            std::cout<<"HIT\nWITNESS ";
            for (int i=0;i<n;++i) std::cout<<(i?",":"")<<literal[i];
            std::cout<<'\n'<<std::flush;
            return Found;
        }
        Axis axis=next_axis(ymin,ymax,rows,columns,state);
        int lo=axis.row?ymax-n+1:0;
        int hi=axis.row?ymin+n-1:n-1;
        Wide occupied=axis.row?(columns>>(lo+offset)):Wide(rows);
        Wide choices=candidates(axis,lo,hi,occupied,state);
        if (!fixed.empty()) {
            int other=axis.row?fixed[axis.target]:fixed_column_row(axis.target);
            if (other<lo || other>hi) return Absent;
            choices &= Wide(1)<<(other-lo);
        }
        while (choices) {
            int v=lo+first_wide(choices);
            choices &= choices-1;
            Point p=axis.row?Point{axis.target,v}:Point{v,axis.target};
            Outcome result=add(p,ymin,ymax,rows,columns,state);
            if (result!=Absent) return result;
        }
        return Absent;
    }
public:
    Search(const Geometry& g,int budget,Clock::time_point stop,std::vector<int> path={})
        :geom(g),n(g.n),cap(std::min(budget,n*(n-1)/2)),board(bit(n)-1),deadline(stop),fixed(std::move(path)) {}
    bool expired() const { return stopping || Clock::now()>=deadline; }
    Outcome rank(Pin pin) {
        if (expired()) return Interrupted;
        if (cap<1) return Absent;
        placed[0]={0,0};
        placed[1]={n-1,pin.g};
        int firstLength=square(n-1)+square(pin.g);
        Summary state;
        state.include(geom.q[firstLength]);
        active[firstLength]=1;
        used=1;
        stack[0]=firstLength;
        switch_partners(0,1);
        depth=2;
        Outcome result=add({n/2,pin.t},0,pin.g,bit(0)|bit(n-1),
                           (Wide(1)<<offset)|(Wide(1)<<(pin.g+offset)),state);
        switch_partners(0,1);
        active[firstLength]=0;
        used=0;
        depth=0;
        return result;
    }
};
static int integer(const std::string& s) {
    size_t tail=0;
    long long value=std::stoll(s,&tail,10);
    if (tail!=s.size() || value<0 || value>std::numeric_limits<int>::max())
        throw std::invalid_argument("expected nonnegative integer");
    return static_cast<int>(value);
}
static std::vector<int> path_input(int n,const std::string& text) {
    if (text.empty() || text.back()==',') throw std::invalid_argument("bad board");
    std::vector<int> p;
    Word seen=0;
    std::istringstream stream(text);
    std::string field;
    while (std::getline(stream,field,',')) {
        int v=integer(field);
        if (v>=n || (seen&bit(v))) throw std::invalid_argument("not a permutation");
        seen |= bit(v);
        p.push_back(v);
    }
    if (int(p.size())!=n) throw std::invalid_argument("wrong board length");
    int base=p[0], sign=p.back()>base?1:-1;
    for (int& v:p) v=sign*(v-base);
    int g=p.back();
    if (n%2 && 2*p[n/2]>g) {
        std::reverse(p.begin(),p.end());
        for (int& v:p) v=g-v;
    }
    return p;
}
int main(int argc,char** argv) {
    try {
        const auto start=Clock::now();
        if (argc<3) throw std::invalid_argument("count N | path N CAP CSV | run N CAP BEGIN END WALL_SECONDS");
        std::string action=argv[1];
        int n=integer(argv[2]);
        if (n<5 || n>sideLimit) throw std::invalid_argument("N must be 5 through 49");
        auto pins=partition(n);
        if (action=="count" && argc==3) {
            std::cout<<"CASES "<<pins.size()<<'\n';
            return 0;
        }
        if (action=="path" && argc==5) {
            int cap=integer(argv[3]);
            auto fixed=path_input(n,argv[4]);
            Geometry geom(n);
            Search engine(geom,cap,Clock::time_point::max(),fixed);
            Outcome result=engine.rank({fixed.back(),fixed[n/2]});
            if (result==Found) return 0;
            std::cout<<"MISS\n";
            return 1;
        }
        if (action=="run" && argc==7) {
            int cap=integer(argv[3]),begin=integer(argv[4]),end=integer(argv[5]);
            if (begin>end || end>int(pins.size())) throw std::invalid_argument("bad half-open ranks");
            std::string raw=argv[6];
            size_t tail=0;
            double seconds=std::stod(raw,&tail);
            if (tail!=raw.size() || !std::isfinite(seconds) || seconds<0 || seconds>8640000)
                throw std::invalid_argument("bad wall limit");
            auto deadline=start+std::chrono::duration_cast<Clock::duration>(
                    std::chrono::duration<double>(seconds));
            std::signal(SIGINT,stop_requested);
            std::signal(SIGTERM,stop_requested);
            auto incomplete=[&](int next){
                std::cout<<"INTERRUPTED "<<begin<<" "<<next<<" "<<end<<'\n'<<std::flush;
                return 2;
            };
            if (begin<end) {
                if (Clock::now()>=deadline) return incomplete(begin);
                Geometry geom(n);
                Search engine(geom,cap,deadline);
                for (int i=begin;i<end;++i) {
                    Outcome result=engine.rank(pins[i]);
                    if (result==Found) return 0;
                    if (result==Interrupted || engine.expired()) return incomplete(i);
                }
            }
            std::cout<<"CLOSED "<<begin<<" "<<end<<'\n';
            return 0;
        }
        throw std::invalid_argument("bad command or argument count");
    } catch (const std::exception& e) {
        std::cerr<<e.what()<<'\n';
        return 64;
    }
}
