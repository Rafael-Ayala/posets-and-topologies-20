// Include after the Lattice, Mask, Word and Result declarations.
// Exact three-marked-minimum cubic ideal-lattice kernel for cores of <=14 points.
// For each binary 3-by-3 incidence matrix, find a rank-one cut decomposition
// of its two-color pattern. All but C6 and the domino have such a decomposition.
#pragma once
#include <map>

namespace rank3 {
enum Op { One, LatticeSize, Product, Join, Meet, LeftOpen, RightOpen, Closed };
struct Expr { Op op; int a=-1,b=-1; };
struct Program {
    std::vector<Expr> nodes;
    std::map<std::array<int,3>, int> lookup;
    std::map<int,unsigned> roots;
    unsigned cycle=0, domino=0;
    int expr(Op op,int a=-1,int b=-1) {
        if ((op==Product || op==Join || op==Meet) && a>b) std::swap(a,b);
        std::array<int,3> key{op,a,b};
        auto it=lookup.find(key);
        if (it!=lookup.end()) return it->second;
        int id=nodes.size();
        lookup.emplace(key,id);
        nodes.push_back({op,a,b});
        return id;
    }
    void graph(unsigned bits, unsigned multiplicity) {
        unsigned adj[6]={};
        for (int i=0; i<3; ++i) for (int j=0; j<3; ++j) {
            if ((bits>>(3*i+j))&1) { adj[i]|=1u<<(3+j); adj[3+j]|=1u<<i; }
        }
        // For a split of a fixed graph, the active vertices in a part all
        // have the same outside neighbors. Their common side gives a single
        // summary, the join of the left ideals or the meet of the right ones.
        unsigned border[64]={}, split[64]={};
        bool ok[64]={};
        for (unsigned s=1; s<64; ++s) {
            unsigned ext=0; bool good=true;
            for (unsigned v=0; v<6; ++v) if (s&(1u<<v)) {
                unsigned other=adj[v]&~s;
                if (!other) continue;
                border[s]|=1u<<v;
                if (ext && ext!=other) good=false;
                ext=other;
            }
            if (!good) continue;
            if (!(s&(s-1))) {ok[s]=true;continue;}
            for (unsigned a=(s-1)&s; a; a=(a-1)&s) {
                unsigned b=s^a;
                if (ok[a]&&ok[b]) {ok[s]=true;split[s]=a;break;}
            }
        }
        if (!ok[63]) {
            int edges=__builtin_popcount(bits);
            unsigned minDegree=6;
            for (auto mask: adj) minDegree=std::min(minDegree,(unsigned)__builtin_popcount(mask));
            if (minDegree!=2 || (edges!=6 && edges!=7)) throw std::logic_error("unexpected pattern");
            if (edges==6) cycle+=multiplicity; else domino+=multiplicity;
            return;
        }
        auto make=[&](auto& self, unsigned s)->int {
            if (!(s&(s-1))) return expr(border[s] ? One : LatticeSize);
            unsigned a=split[s], b=s^a, aa=border[a], bb=border[b];
            int i=self(self,a), j=self(self,b);
            if (!aa || !bb) return expr(Product,i,j);
            bool cross = (adj[__builtin_ctz(aa)]&b)!=0;
            if (!cross) return expr((aa&7) ? Join : Meet,i,j);
            if (!(aa&7)) {std::swap(aa,bb);std::swap(i,j);}
            Op op=Closed;
            if (border[s]&aa) op=LeftOpen;
            if (border[s]&bb) op=RightOpen;
            return expr(op,i,j);
        };
        roots[make(make,63)] += multiplicity;
    }
    Program() {
        // Rows and columns can be permuted independently without changing
        // the summand. Do not transpose: the core need not be self-dual.
        std::map<unsigned,unsigned> classes;
        for (unsigned g=0;g<512;++g) {
            unsigned canonical=g;
            std::array<unsigned,3> p{0,1,2},q{0,1,2};
            do { do {
                unsigned mapped=0;
                for (unsigned i=0;i<3;++i) for (unsigned j=0;j<3;++j)
                    mapped |= ((g>>(3*i+j))&1) << (3*p[i]+q[j]);
                canonical=std::min(canonical,mapped);
            } while (std::next_permutation(q.begin(),q.end()));
            } while (std::next_permutation(p.begin(),p.end()));
            ++classes[canonical];
        }
        for (auto [g,count]:classes) graph(g,count);
        if (roots.size()!=34 || cycle!=6 || domino!=18) throw std::logic_error("wrong graph classification");
    }
};

template<class T> void zeta(const Lattice& lat,std::vector<T>& v,bool up,bool inverse=false) {
    auto update=[&](unsigned l,unsigned h) {
        if (up) std::swap(l,h);
        if (inverse) v[h]-=v[l]; else v[h]+=v[l];
    };
    if (up!=inverse) {
        for (auto it=lat.edges.rbegin();it!=lat.edges.rend();++it) update(it->first,it->second);
    } else {
        for (auto [l,h]:lat.edges) update(l,h);
    }
}

using Scores = std::array<Result,36>;

template<class T> void easy(const Program& program,const Lattice& lat,Scores& scores) {
    unsigned d=lat.masks.size();
    std::vector<std::vector<T>> val(program.nodes.size());
    // A scalar occupies one entry. The d=1 lattice is handled by the caller.
    for (unsigned n=0;n<program.nodes.size();++n) {
        auto rule=program.nodes[n];
        auto& out=val[n];
        if (rule.op==One) {out.assign(d,1);continue;}
        if (rule.op==LatticeSize) {out={d};continue;}
        const auto& a=val[rule.a]; const auto& b=val[rule.b];
        switch (rule.op) {
        case Product: {
            const auto& vec=a.size()>1?a:b;
            T coeff=a.size()>1?b[0]:a[0];
            out=vec;
            for (T& x:out) x*=coeff;
            break;
        }
        case Join: case Meet: {
            bool up=rule.op==Meet;
            out=a; auto v=b;
            zeta(lat,out,up);zeta(lat,v,up);
            for(unsigned i=0;i<d;++i) out[i]*=v[i];
            zeta(lat,out,up,true);
            break;
        }
        case LeftOpen: {
            out=b; zeta(lat,out,true);
            for(unsigned i=0;i<d;++i) out[i]*=a[i];
            break;
        }
        case Closed: case RightOpen: {
            out=a;zeta(lat,out,false);
            for(unsigned i=0;i<d;++i) out[i]*=b[i];
            if(rule.op==Closed) {T s=std::accumulate(out.begin(),out.end(),T(0));out={s};}
            break;
        }
        default: throw std::logic_error("unknown operation");
        }
    }
    unsigned k=0;
    for (const auto& root:program.roots) scores[k++]=val[root.first][0];
}

inline Scores pattern_scores(const Program& program,const Lattice& lat) {
    unsigned d=lat.masks.size();
    Scores scores{};
    if (d==1) {scores.fill(1);return scores;}
    // A single-pattern subexpression has at most d^6 assignments.
    if (d<=1024) easy<Word>(program,lat,scores);
    else easy<Result>(program,lat,scores);
    // One alternating three-edge path from lower x to upper y:
    // h(x,y) = sum_{u subset y} above[x union u]. The square counts a
    // pair of paths with common endpoints; the domino additionally requires x<=y.
    std::vector<Word> path(d);
    Result cycle=0,domino=0;
    for(Mask x:lat.masks) {
        for(unsigned i=0;i<d;++i) path[i]=lat.above[lat.index[x|lat.masks[i]]];
        zeta(lat,path,false);
        for(unsigned i=0;i<d;++i) {
            Word w=path[i]*path[i]; // <= d^4 <= 2^56 for m<=14.
            cycle+=w;
            if(!(x&~lat.masks[i])) domino+=w;
        }
    }
    scores[34]=cycle;scores[35]=domino;
    return scores;
}

inline Result weighted(const Program& program,const Scores& scores) {
    unsigned k=0;
    Result total=0;
    for (const auto& root:program.roots) total+=scores[k++]*root.second;
    return total+program.cycle*scores[34]+program.domino*scores[35];
}

inline const Program& compiled() {
    static const Program program;
    return program;
}

inline Result kernel(const Lattice& lat) {
    return weighted(compiled(),pattern_scores(compiled(),lat));
}

inline Result kernel(const Predecessors& pred,const Lattice& lat) {
    // Disjoint sums of cores give direct products of ideal lattices. Each
    // graph homomorphism count then multiplies independently over components.
    if (pred.empty()) return 512;
    const unsigned n=pred.size();
    std::array<Mask,14> comps{};
    unsigned count=0;
    for (unsigned v=0;v<n;++v) {
        Mask block=Mask(1)<<v;
        for (unsigned i=0;i<count;) {
            if (pred[v]&comps[i]) {block|=comps[i];comps[i]=comps[--count];}
            else ++i;
        }
        comps[count++]=block;
    }
    if (count==1) return kernel(lat);
    Scores product;
    product.fill(1);
    for (unsigned i=0;i<count;++i) {
        Predecessors sub;
        for (Mask m=comps[i];m;m&=m-1) {
            unsigned v=__builtin_ctz(m), k=0;
            Mask projected=0;
            for (Mask u=comps[i]&((Mask(1)<<v)-1);u;u&=u-1) {
                if (pred[v]&(u&-u)) projected|=Mask(1)<<k;
                ++k;
            }
            sub.push_back(projected);
        }
        auto part=pattern_scores(compiled(),Lattice(sub));
        for (unsigned j=0;j<product.size();++j) product[j]*=part[j];
    }
    return weighted(compiled(),product);
}
}
