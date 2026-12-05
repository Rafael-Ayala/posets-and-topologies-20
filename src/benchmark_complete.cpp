// Exhaustive small-order timing fixtures and one-insertion cubic baseline.
#define main direct_bench_test_main
#include "direct_kernels.cpp"
#undef main
#include <fstream>
#include <set>
using Key=std::array<unsigned short,10>;
Key canonical(const Predecessors& pred) {
    Key best; best.fill(65535);
    Key key{},pos{};
    unsigned n=pred.size();
    auto rec=[&](auto&& self, unsigned p, Mask left)->void{
        if (p==n) { best=std::min(best,key); return;}
        for(Mask s=left; s; s&=s-1){
            unsigned x=__builtin_ctz(s);
            if (pred[x]&left) continue;
            unsigned m=0;
            for(Mask t=pred[x];t;t&=t-1) m|=1<<pos[__builtin_ctz(t)];
            key[p]=m;
            if (std::lexicographical_compare(best.begin(),best.begin()+p+1,key.begin(),key.begin()+p+1)) continue;
            pos[x]=p;
            self(self,p+1,left ^ (1u<<x));
        }
    };
    rec(rec,0,(Mask(1)<<n)-1);
    return best;
}
int generate(unsigned max_order, const std::string& directory){
    std::set<Key> prev;prev.insert(Key{});
    for(unsigned n=0;n<=max_order;++n){
        std::ofstream out(directory + "/fixture_"+std::to_string(n)+".d6");
        Word w=0; unsigned f=1;
        for(unsigned i=2;i<=n;++i) f*=i;
        std::set<Key> next;
        for(const auto& key:prev){
            Predecessors pred(key.begin(),key.begin()+n);
            w+=f/PosetAutomorphisms(pred).order();
            std::string s="&";s+=static_cast<char>(63+n);
            unsigned char bits=0,j=0;
            // write relabeled Hasse edges in reverse vertex order
            for(unsigned a=0;a<n;++a) for(unsigned b=0;b<n;++b){
                unsigned x=n-1-a,y=n-1-b;
                bool cover=(pred[y]>>x)&1U;
                for(Mask t=pred[y];cover&&t;t&=t-1)
                    if(pred[__builtin_ctz(t)]&(1u<<x)) cover=false;
                bits=(bits<<1)|cover;
                if (++j==6) {s+=static_cast<char>(63+bits);bits=j=0;}
            }
            if(j)s+=static_cast<char>(63+(bits<<(6-j)));
            out<<s<<"\n";
            if(n<max_order){
                Lattice lat(pred);
                for(Mask ideal:lat.masks){pred.push_back(ideal);next.insert(canonical(pred));pred.pop_back();}
            }
        }
        std::cout<<n<<" "<<prev.size()<<" "<<w<<std::endl;
        prev.swap(next);
    }
    return 0;
}

void print_decimal(Result value) {
    if (value > 9) print_decimal(value / 10);
    std::cout << static_cast<char>('0' + value % 10);
}

int scan(unsigned m, bool unique) {
    Word factorial = 1;
    for (unsigned i=2; i<=m; ++i) factorial *= i;
    std::string line;
    Result total = 0;
    while (std::getline(std::cin, line)) {
        if (line.empty()) continue;
        auto pred = read_digraph6(line, m);
        Word weight = factorial / PosetAutomorphisms(pred).order();
        Lattice lattice(pred);
        if (unique) {
            Result d = lattice.masks.size() + 1;
            total += (m+1) * weight * d*d*d;
        } else total += weight * one_insertion(pred, lattice);
    }
    print_decimal(total);
    std::cout << "\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 3) return 2;
    unsigned m = std::stoul(argv[2]);
    if (m>10) return 2;
    std::string mode = argv[1];
    if (mode=="generate" && argc==4) return generate(m, argv[3]);
    if (mode=="single" && argc==3) return scan(m,false);
    if (mode=="unique" && argc==3) return scan(m,true);
    return 2;
}
