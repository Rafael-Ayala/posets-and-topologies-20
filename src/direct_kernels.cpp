#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

// C++17 reference implementation of the two expensive strata of the
// marked-minimum sieve. Q is in linear-extension order. The microbenchmark
// uses synthetic inputs, not an enumeration of isomorphism classes.
using Mask = std::uint32_t;
using Word = std::uint64_t;
using Result = __uint128_t;
using Edge = std::pair<unsigned, unsigned>;
using Predecessors = std::vector<Mask>;
using Clock = std::chrono::steady_clock;

struct Lattice {
    std::vector<Mask> masks{0};
    std::vector<unsigned> index;
    std::vector<Edge> edges;
    std::vector<Word> below, above;

    explicit Lattice(const Predecessors& pred) : index(Mask(1) << pred.size()) {
        for (unsigned x = 0; x < pred.size(); ++x) {
            unsigned end = masks.size();
            for (unsigned i = 0; i < end; ++i) {
                Mask s = masks[i];
                if ((s & pred[x]) != pred[x]) continue;
                index[s | (Mask(1) << x)] = masks.size();
                masks.push_back(s | (Mask(1) << x));
            }
        }
        for (unsigned x = 0; x < pred.size(); ++x) {
            Mask bit = Mask(1) << x;
            for (unsigned i = 0; i < masks.size(); ++i) {
                Mask s = masks[i];
                if (!(s & bit) && (s & pred[x]) == pred[x])
                    edges.emplace_back(i, index[s | bit]);
            }
        }
        below.assign(masks.size(), 1);
        above = below;
        for (auto [l,h] : edges) below[h] += below[l];
        for (auto it = edges.rbegin(); it != edges.rend(); ++it)
            above[it->first] += above[it->second];
    }
};

#include "rank3_kernel.hpp"

struct Value {
    Word z1, z2, m1, m2, m3;
    void add_zeta(const Value& a) { z1 += a.z1; z2 += a.z2; }
    void subtract_mobius(const Value& a) { m1 -= a.m1; m2 -= a.m2; m3 -= a.m3; }
};

// Sum (f(I)+f(J)+c+f(I join J))^3 over the entire lattice;
// join=false evaluates the order-dual formula with meet instead of join.
Result pair_cube(const Lattice& lat, const std::vector<Word>& f, Word c,
                 bool join, std::vector<Value>& v) {
    const unsigned d = f.size();
    Result sf1 = 0, sf2 = 0, sf3 = 0;
    for (unsigned i = 0; i < d; ++i) {
        Word x = f[i], g = x + c;
        sf1 += x;
        sf2 += x*x;
        sf3 += x*x*x;
        v[i] = {x, x*x, g, g*g, g*g*g};
    }
    if (join) {
        for (auto [l,h] : lat.edges) {
            v[h].add_zeta(v[l]);
            v[l].subtract_mobius(v[h]);
        }
    } else {
        for (auto it = lat.edges.rbegin(); it != lat.edges.rend(); ++it) {
            auto [l,h] = *it;
            v[l].add_zeta(v[h]);
            v[h].subtract_mobius(v[l]);
        }
    }
    const std::vector<Word>& z0 = join ? lat.below : lat.above;
    Result total = 2*d*sf3 + 6*sf1*sf2;
    for (unsigned i = 0; i < d; ++i) {
        const Value& a = v[i];
        Result count = z0[i], sum = a.z1;
        total += 6*a.m1*(count*a.z2 + sum*sum) +
                 6*a.m2*sum*count + a.m3*count*count;
    }
    return total;
}

Result two_minima(const Lattice& lat) {
    std::vector<Value> scratch(lat.masks.size());
    return pair_cube(lat, lat.below, lat.masks.size(), false, scratch);
}

Result three_minima(const Lattice& lat) {
    unsigned d = lat.masks.size();
    std::vector<Value> scratch(d);
    std::vector<Word> f(d);
    Result total = 0;
    for (Mask y : lat.masks) {
        for (unsigned i = 0; i < d; ++i)
            f[i] = lat.above[i] + lat.above[lat.index[y | lat.masks[i]]];
        total += pair_cube(lat, f, f[0], true, scratch);
    }
    return total;
}

// General exponent r for the smaller strata. The fast cubic above avoids
// unnecessary high-precision tables at the frontier. The kernel only
// handles n+r=17 with r>=4 in this benchmark. Up to the fixed color choices,
// the number of possible boundary relations is at most 123 binary choices
// over all these strata, so per-parent totals fit in unsigned 128 bits.
template<typename T>
Result larger_kernel(const Lattice& lat, unsigned r) {
    const unsigned d = lat.masks.size();
    const unsigned cols = r+1;
    std::vector<T> zeta(cols*d), mobius(cols*d);
    std::vector<Word> f(d);
    std::vector<unsigned> choose(cols*cols,0);
    for (unsigned n=0; n<=r; ++n) {
        choose[n*cols] = choose[n*cols+n] = 1;
        for (unsigned j=1; j<n; ++j)
            choose[n*cols+j] = choose[(n-1)*cols+j-1] + choose[(n-1)*cols+j];
    }
    Result total = 0;
    for (Mask y : lat.masks) {
        for (unsigned i=0; i<d; ++i)
            f[i] = lat.above[i] + lat.above[lat.index[y|lat.masks[i]]];
        for (unsigned i=0; i<d; ++i) {
            T px=1, pg=1;
            for (unsigned e=0; e<=r; ++e) {
                zeta[i*cols+e] = px;
                mobius[i*cols+e] = pg;
                if (e<r) { px*=f[i]; pg*=f[0]+f[i]; }
            }
        }
        for (auto [l,h] : lat.edges) {
            for (unsigned e=0; e<=r; ++e) {
                zeta[h*cols+e] += zeta[l*cols+e];
                mobius[l*cols+e] -= mobius[h*cols+e];
            }
        }
        for (unsigned a=0; a<=r; ++a) {
            for (unsigned b=a; a+b<=r; ++b) {
                unsigned c = r-a-b;
                Result term = 0;
                for (unsigned i=0; i<d; ++i)
                    term += static_cast<Result>(zeta[i*cols+a]) * zeta[i*cols+b] *
                            mobius[i*cols+c];
                unsigned coef = choose[r*cols+a] * choose[(r-a)*cols+b];
                total += (a==b ? coef : 2*coef) * term;
            }
        }
    }
    return total;
}

Result many_minima(const Lattice& lat, unsigned r) {
    // Largest raw power is (4d)^r, largest downset sum is d(2d)^r.
    // Do the conservative integer-power bound with exact arithmetic.
    Result a=1,b=lat.masks.size();
    for (unsigned e=0; e<r; ++e) { a*=4*lat.masks.size(); b*=2*lat.masks.size(); }
    if (a<=UINT64_MAX && b<=UINT64_MAX)
        return larger_kernel<Word>(lat,r);
    return larger_kernel<Result>(lat,r);
}

// Direct single-insertion cubic harvest, matching the mathematical kernel
// of Ayala's Algorithm 1, with constant-time incremental B*(J) updates.
Result one_insertion(const Predecessors& pred, const Lattice& lat) {
    const unsigned d = lat.masks.size();
    std::vector<std::array<Word,3>> zeta(d);
    for (unsigned i = 0; i < d; ++i) {
        Word b = lat.above[i];
        zeta[i] = {b,b*b,b*b*b};
    }
    for (auto [l,h] : lat.edges)
        for (unsigned j = 0; j < 3; ++j) zeta[h][j] += zeta[l][j];
    Result total = 0;
    Mask all = (Mask(1) << pred.size()) - 1;
    std::vector<Mask> common(d,all);
    for (unsigned i = d; i-- > 0;) {
        Mask caller = lat.masks[i], outside = all ^ caller;
        if (outside) {
            // The lowest-numbered omitted vertex has all its predecessors
            // in J, so J + x is an ideal already processed in reverse order.
            unsigned x = __builtin_ctz(outside);
            Mask bit = Mask(1) << x;
            common[i] = common[lat.index[caller|bit]] & (pred[x]|bit);
        }
        Mask down = caller & common[i];
        unsigned s = lat.index[down];
        Result a = lat.below[i];
        total += a*a*a*lat.below[s] + 3*a*a*zeta[s][0]
                 + 3*a*zeta[s][1] + zeta[s][2];
    }
    return total;
}

void check(const Lattice& lat) {
    const auto& m = lat.masks;
    unsigned d = m.size();
    Result r2 = 0, r3 = 0, r4 = 0;
    for (Mask x : m) for (Mask y : m) {
        Word pair = d + lat.below[lat.index[x]] + lat.below[lat.index[y]]
                      + lat.below[lat.index[x & y]];
        r2 += pair*pair*pair;
        for (Mask z : m) {
            Word base = 0;
            for (Mask v : std::array<Mask,8>{0,x,y,z,x|y,x|z,y|z,x|y|z})
                base += lat.above[lat.index[v]];
            r3 += base*base*base;
            r4 += base*base*base*base;
        }
    }
    if (r2 != two_minima(lat) || r3 != three_minima(lat) || r3 != rank3::kernel(lat) || r4 != many_minima(lat,4))
        throw std::runtime_error("explicit ideal-tuple sums disagree");
}

Predecessors synthetic(unsigned n, unsigned sample) {
    // Coupled across sizes: the first 14 labels see the same random trials
    // and layers at sizes 14, 15 and 16. No representativeness is assumed.
    std::mt19937 rng(190000 + sample);
    unsigned density[] = {15,25,40,50};
    Predecessors pred(n);
    for (unsigned j = 0; j < n; ++j) for (unsigned i = 0; i < j; ++i) {
        const bool drawn = rng()%100 < density[sample%4];
        bool allowed = sample%4 < 3 || ((i/5) + 1 == j/5);
        if (drawn && allowed) pred[j] |= (Mask(1) << i) | pred[i];
    }
    return pred;
}

// Decode standard nauty digraph6 (small-order encoding) and topologically
// sort the arcs before closing the strict predecessor relation. Both t and
// o output from genposetg are supported.
Predecessors read_digraph6(const std::string& line, unsigned m) {
    if (line.size() != 2+(m*m+5)/6 || line[0]!='&' ||
        static_cast<unsigned char>(line[1])!=63+m)
        throw std::runtime_error("wrong size, order or prefix in digraph6 record");
    std::array<Mask,16> incoming{};
    for (unsigned b=0; b+2<line.size(); ++b) {
        unsigned c = static_cast<unsigned char>(line[b+2]);
        if (c<63 || c>126) throw std::runtime_error("invalid digraph6 byte");
        unsigned bits=c-63;
        for (unsigned k=0; k<6; ++k) if ((bits>>(5-k))&1U) {
            unsigned t=6*b+k;
            if (t>=m*m) throw std::runtime_error("invalid padding in digraph6");
            incoming[t%m] |= Mask(1)<<(t/m);
        }
    }
    Predecessors pred(m);
    std::array<unsigned,16> position{};
    Mask placed=0;
    for (unsigned p=0; p<m; ++p) {
        unsigned v=0;
        while (v<m && (((placed>>v)&1U) || (incoming[v]&~placed))) ++v;
        if (v==m) throw std::runtime_error("cyclic digraph supplied as poset");
        for (Mask s=incoming[v]; s; s &= s-1) {
            unsigned x=position[__builtin_ctz(s)];
            pred[p] |= (Mask(1)<<x)|pred[x];
        }
        position[v]=p;
        placed |= Mask(1)<<v;
    }
    return pred;
}

// Refinement gives necessary conditions on each vertex image, and exact
// backtracking enforces every order relation. Unused target vertices having
// identical open predecessor and successor sets can be exchanged, so only
// one branch per twin class is explored, with the class multiplicity.
class PosetAutomorphisms {
    using Candidates=std::array<Mask,16>;
    unsigned n;
    Mask all;
    Candidates pred{}, succ{}, twins{};

    Word complete(Mask left, const Candidates& candidates) const {
        if (!left) return 1;
        unsigned chosen=0, best=17;
        for (Mask s=left; s; s&=s-1) {
            unsigned x=__builtin_ctz(s), count=__builtin_popcount(candidates[x]);
            if (count<best) { best=count; chosen=x; }
        }
        if (!best) return 0;
        Mask remain=left ^ (Mask(1)<<chosen);
        Word ways=0;
        for (Mask images=candidates[chosen]; images;) {
            unsigned v=__builtin_ctz(images);
            Mask equivalent=images&twins[v];
            images &= ~equivalent;
            Mask unrelated=all & ~(pred[v]|succ[v]|(Mask(1)<<v));
            Candidates next=candidates;
            for (Mask s=remain; s; s&=s-1) {
                unsigned x=__builtin_ctz(s);
                if ((pred[chosen]>>x)&1U) next[x] &= pred[v];
                else if ((succ[chosen]>>x)&1U) next[x] &= succ[v];
                else next[x] &= unrelated;
            }
            ways += __builtin_popcount(equivalent) * complete(remain,next);
        }
        return ways;
    }
public:
    explicit PosetAutomorphisms(const Predecessors& predecessors)
        : n(predecessors.size()), all((Mask(1)<<n)-1) {
        for (unsigned i=0; i<n; ++i) {
            pred[i]=predecessors[i];
            for (Mask s=pred[i]; s; s&=s-1) succ[__builtin_ctz(s)] |= Mask(1)<<i;
        }
        for (unsigned i=0; i<n; ++i) for (unsigned j=0; j<n; ++j)
            if (pred[i]==pred[j] && succ[i]==succ[j]) twins[i] |= Mask(1)<<j;
    }
    Word order() const {
        if (!n) return 1;
        Candidates colors{};
        colors[0]=all;
        unsigned count=1;
        for (;;) {
            Candidates refined{};
            unsigned size=0;
            for (unsigned i=0; i<count; ++i) {
                for (Mask group=colors[i]; group;) {
                    unsigned x=__builtin_ctz(group);
                    Mask same=Mask(1)<<x;
                    for (Mask s=group^same; s; s&=s-1) {
                        unsigned y=__builtin_ctz(s);
                        bool match=true;
                        for (unsigned c=0; c<count; ++c) {
                            if (__builtin_popcount(pred[x]&colors[c])!=__builtin_popcount(pred[y]&colors[c]) ||
                                __builtin_popcount(succ[x]&colors[c])!=__builtin_popcount(succ[y]&colors[c])) {
                                match=false; break;
                            }
                        }
                        if (match) same |= Mask(1)<<y;
                    }
                    refined[size++]=same;
                    group &= ~same;
                }
            }
            colors=refined;
            if (size==count) break;
            count=size;
        }
        Candidates candidates{};
        Mask pending=0;
        Word factor=1;
        for (unsigned c=0; c<count; ++c) {
            Mask cls=colors[c];
            if ((cls&~twins[__builtin_ctz(cls)])==0) {
                for (unsigned k=2; k<=static_cast<unsigned>(__builtin_popcount(cls)); ++k) factor*=k;
            } else {
                pending |= cls;
                for (Mask s=cls; s; s&=s-1) candidates[__builtin_ctz(s)]=cls;
            }
        }
        // A removed color class is a true twin class. Stable refinement fixes
        // whether each remaining class is completely below, above or
        // incomparable to it, so its permutations factor independently.
        return factor*complete(pending,candidates);
    }
};

// Independent factorial-time oracle on tiny inputs. This traverses every
// naturally-labelled order by adjoining a final maximal element.
void verify_automorphisms(Predecessors& pred, unsigned limit) {
    const unsigned n=pred.size();
    std::vector<unsigned> perm(n);
    std::iota(perm.begin(),perm.end(),0);
    Word answer=0;
    do {
        bool ok=true;
        for (unsigned i=0; i<n && ok; ++i) {
            Mask mapped=0;
            for (Mask s=pred[i]; s; s&=s-1) mapped |= Mask(1)<<perm[__builtin_ctz(s)];
            ok=(mapped==pred[perm[i]]);
        }
        answer+=ok;
    } while (std::next_permutation(perm.begin(),perm.end()));
    if (PosetAutomorphisms(pred).order()!=answer)
        throw std::runtime_error("automorphism count disagrees with exhaustive permutations");
    if (n==limit) return;
    Lattice lat(pred);
    for (Mask ideal : lat.masks) {
        pred.push_back(ideal);
        verify_automorphisms(pred,limit);
        pred.pop_back();
    }
}

// Harvest already-generated isomorphism representatives. Each nonblank input
// line contains decimal integers: |Aut Q| and the m strict predecessor masks
// in a linear extension. Covers or transitive closures are both accepted.
// Feeding every isomorphism class once gives the full marked-extremum term.
int harvest(unsigned m, unsigned r, bool digraph6) {
    if (r<2 || r>17 || m>15 || m+r>17)
        throw std::runtime_error("requires 2<=r<=17, m<=15, m+r<=17");
    constexpr std::array<Word,4> primes = {2305843009213693951ULL,
        2305843009213693921ULL,2305843009213693907ULL,2305843009213693723ULL};
    std::array<Word,4> residues{}, weights{}, diagonals{};
    Word factorial=1, parents=0;
    for (unsigned k=2; k<=m; ++k) factorial *= k;
    std::string line;
    while (std::getline(std::cin,line)) {
        auto p = line.find_first_not_of(" \t\r");
        if (p==std::string::npos || line[p]=='#') continue;
        Word order=0;
        Predecessors pred(m);
        if (digraph6) {
            if (!line.empty() && line.back()=='\r') line.pop_back();
            if (line.compare(0,12,">>digraph6<<")==0) line.erase(0,12);
            if (line.empty()) continue;
            pred=read_digraph6(line,m);
            order=PosetAutomorphisms(pred).order();
        } else {
            std::istringstream input(line);
            if (!(input>>order) || !order || factorial%order)
                throw std::runtime_error("missing or nondivisor automorphism order");
            for (unsigned x=0; x<m; ++x) {
                Word raw = 0;
                if (!(input>>raw) || raw >= (Word(1)<<x))
                    throw std::runtime_error("missing or invalid predecessor mask");
                pred[x] = static_cast<Mask>(raw);
                for (Mask t=pred[x]; t; t &= t-1)
                    pred[x] |= pred[__builtin_ctz(t)];
            }
            std::string extra;
            if (input>>extra) throw std::runtime_error("extra token in input line");
        }
        Lattice lat(pred);
        Result h = r==2 ? two_minima(lat) : r==3 ? rank3::kernel(pred,lat)
                                                 : many_minima(lat,r);
        Word weight=factorial/order;
        Result diagonal=1;
        for (unsigned e=0; e<r+3; ++e) diagonal*=lat.masks.size();
        for (unsigned i=0; i<primes.size(); ++i) {
            weights[i]=(weights[i]+weight)%primes[i];
            diagonals[i]=(diagonals[i]+(diagonal%primes[i])*weight)%primes[i];
            residues[i] = (residues[i] + (h%primes[i])*weight) % primes[i];
        }
        ++parents;
    }
    if (!std::cin.eof()) throw std::runtime_error("input read error");
    std::cout<<"parents,m,r,p0,p1,p2,p3,weight_p0,weight_p1,weight_p2,weight_p3,diag_p0,diag_p1,diag_p2,diag_p3\n"<<parents<<","<<m<<","<<r;
    for (Word v : residues) std::cout<<","<<v;
    for (Word v : weights) std::cout<<","<<v;
    for (Word v : diagonals) std::cout<<","<<v;
    std::cout<<"\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc==2 && std::string(argv[1])=="--selftest") {
        Predecessors pred;
        verify_automorphisms(pred,6);
        for (unsigned p=0; p<64; ++p) check(Lattice(synthetic(5,p)));
        std::cout<<"Automorphisms agree for all naturally labeled orders through six; "
                   "64 explicit kernel checks passed.\n";
        return 0;
    }
    if (argc==4 && (std::string(argv[1])=="--harvest" || std::string(argv[1])=="--digraph6")) {
        try { return harvest(std::stoul(argv[2]),std::stoul(argv[3]),std::string(argv[1])=="--digraph6"); }
        catch (const std::exception& e) { std::cerr << e.what() << "\n"; return 2; }
    }
    unsigned reps = argc > 1 ? std::stoul(argv[1]) : 80;
    if (!reps) return 1;
    for (unsigned p = 0; p < 16; ++p) check(Lattice(synthetic(5,p)));
    std::cerr << "Explicit pair and triple ideal-loop checks passed (16 small synthetic inputs).\n";
    std::cout << "m,kernel,samples,mean_d,mean_d_squared,mean_us,cum_low64\n";
    for (unsigned n = 0; n <= 16; ++n) {
        Result checksum = 0;
        double time_us = 0, dsum = 0, d2sum = 0;
        for (unsigned p = 0; p < reps; ++p) {
            auto pred = synthetic(n,p);
            auto start = Clock::now();
            Lattice lat(pred);
            if (n < 14) checksum += many_minima(lat,17-n);
            if (n == 14) checksum += rank3::kernel(pred,lat);
            if (n == 15) checksum += two_minima(lat);
            if (n == 16) checksum += one_insertion(pred,lat);
            auto elapsed = Clock::now() - start;
            time_us += std::chrono::duration<double,std::micro>(elapsed).count();
            const double d = lat.masks.size();
            dsum += d;
            d2sum += d*d;
        }
        const char* kernel = n < 14 ? "many_minima" : n == 14 ? "three_minima" : n == 15 ? "two_minima" : "one_insertion";
        std::cout << n << "," << kernel << "," << reps << "," << std::fixed
                  << std::setprecision(2) << dsum/reps << "," << d2sum/reps << ","
                  << time_us/reps << "," << static_cast<Word>(checksum) << std::endl;
    }
    return 0;
}
