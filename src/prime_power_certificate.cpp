// C++17. Example: c++ -O3 -std=c++17 prime_power_certificate.cpp -o cert && ./cert
// Computes P(20) mod 625 and 49 via Burnside fixed-sets on <=8-vertex quotients.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

using Word = std::uint64_t;
using Poset = std::array<int, 8>;  // Strict predecessor masks, in a linear extension.
const int factorial[] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320};
const std::string P[] = {
    "1", "1", "3", "19", "219", "4231", "130023", "6129859", "431723379",
    "44511042511", "6611065248783", "1396281677105899", "414864951055853499",
    "171850728381587059351", "98484324257128207032183", "77567171020440688353049939",
    "83480529785490157813844256579", "122152541250295322862941281269151",
    "241939392597201176602897820148085023", "646099441937791106493755218560442089979"
};
// A397542(m), m=0..11. A fixed unordered pair is a cover in G(n-1,1) labeled orders.
const Word G[] = {1, 2, 10, 98, 1678, 46922, 2049550, 135499898, 13243258318ULL,
                  1878894285002ULL, 381362574101710ULL, 109430505055180058ULL};

int residue(const std::string& number, int modulus) {
    int v = 0;
    for (char c : number) v = (10*v + c - '0') % modulus;
    return v;
}

std::pair<Poset,int> canonical(const Poset& pred, int n) {
    Poset best{}, key{}, image{};
    best.fill(256);
    int multiplicity = 0;
    auto visit = [&](auto&& self, int k, int remaining) -> void {
        if (!remaining) {
            if (key < best) { best = key; multiplicity = 0; }
            if (key == best) ++multiplicity;
            return;
        }
        for (int x = 0; x < n; ++x) {
            if (!(remaining & (1 << x)) || (pred[x] & remaining)) continue;
            int s = 0;
            for (int y = 0; y < n; ++y)
                if (pred[x] & (1 << y)) s |= 1 << image[y];
            key[k] = s;
            if (std::lexicographical_compare(best.begin(), best.begin()+k+1,
                                             key.begin(), key.begin()+k+1)) continue;
            image[x] = k;
            self(self, k+1, remaining ^ (1 << x));
        }
    };
    visit(visit, 0, (1 << n)-1);
    return {best, multiplicity};
}

std::set<Poset> add_maximal(const std::set<Poset>& current, int n) {
    std::set<Poset> next;
    for (Poset p : current) {
        for (int s = 0; s < (1 << n); ++s) {
            bool ideal = true;
            for (int i = 0; i < n; ++i)
                if ((s & (1 << i)) && (p[i] & ~s)) ideal = false;
            if (ideal) { p[n] = s; next.insert(canonical(p, n+1).first); }
        }
    }
    return next;
}

int sumsets[32][32];  // Minkowski sum in F_5 for two 5-bit masks.

Word decorations(int r, int profile) {
    bool related[4][4]{}, full[4][4]{};
    int masks[4][4]{};
    for (int b = 1; b < r; ++b) for (int a = 0; a < b; ++a) {
        related[a][b] = (profile % 3 != 0);
        full[a][b] = (profile % 3 == 2);
        profile /= 3;
    }
    std::vector<std::pair<int,int>> pairs;
    for (int gap = 1; gap < r; ++gap)
        for (int a = 0; a+gap < r; ++a)
            if (related[a][a+gap]) pairs.emplace_back(a, a+gap);
    auto visit = [&](auto&& self, std::size_t i) -> Word {
        if (i == pairs.size()) return 1;
        auto [a,b] = pairs[i];
        int required = full[a][b] ? 31 : 0;
        for (int k = a+1; k < b; ++k)
            required |= sumsets[masks[a][k]][masks[k][b]];
        Word count = 0;
        for (int s = 1; s <= 31; ++s)
            if (!(required & ~s)) { masks[a][b] = s; count += self(self, i+1); }
        masks[a][b] = 0;
        return count;
    };
    return visit(visit, 0);
}

Word sum_over_marks(const Poset& p, int q, int r) {
    static std::map<std::pair<int,int>, Word> memo;
    Word result = 0;
    for (int marked = 0; marked < (1 << q); ++marked) {
        if (__builtin_popcount(static_cast<unsigned>(marked)) != r) continue;
        int code = 0, power = 1;
        for (int b = 1; b < q; ++b) if (marked & (1 << b)) {
            for (int a = 0; a < b; ++a) if (marked & (1 << a)) {
                if (p[b] & (1 << a)) {
                    bool forced = false;
                    for (int k = a+1; k < b; ++k)
                        if (!(marked & (1 << k)) && (p[k] & (1 << a)) && (p[b] & (1 << k)))
                            forced = true;
                    code += (1 + static_cast<int>(forced))*power;
                }
                power *= 3;
            }
        }
        auto key = std::make_pair(r, code);
        if (!memo.count(key)) memo[key] = decorations(r, code);
        result += memo[key];
    }
    return result;
}

int choose(int n, int k) { return factorial[n]/(factorial[k]*factorial[n-k]); }

int main() {
    for (int a = 0; a < 32; ++a) for (int b = 0; b < 32; ++b)
        for (int x = 0; x < 5; ++x) for (int y = 0; y < 5; ++y)
            if ((a & (1 << x)) && (b & (1 << y))) sumsets[a][b] |= 1 << ((x+y)%5);

    std::set<Poset> shapes{Poset{}};
    Word fixed[9][5]{};
    for (int q = 0; q <= 8; ++q) {
        Word total = 0;
        for (const Poset& p : shapes) {
            int aut = canonical(p, q).second;
            assert(aut > 0 && factorial[q] % aut == 0);
            Word w = factorial[q]/aut;
            total += w;
            for (int r = 2; r <= 4 && r <= q; ++r)
                if (r != 4 || q == 4) fixed[q][r] += w*sum_over_marks(p,q,r);
        }
        assert(total == std::stoull(P[q]));
        for (int r = 2; r <= 4 && r <= q; ++r) {
            if (r == 4 && q != 4) continue;
            assert(fixed[q][r] % choose(q,r) == 0);
            fixed[q][r] /= choose(q,r);
        }
        if (q >= 2) assert(fixed[q][2] == total + 30*G[q-1]);
        if (q < 8) shapes = add_maximal(shapes, q);
    }
    std::cout << "F3(20) = " << fixed[8][3] << ", F4(20) = " << fixed[4][4] << '\n';

    for (int n = 10; n <= 20; ++n) {
        int h = n/5, mod = 1;
        for (int j = 0; j < h; ++j) mod *= 5;
        Word fix[5]{};
        fix[1] = residue(P[n-4],mod);
        fix[2] = (residue(P[n-8],mod) + 30*(G[n-9]%mod))%mod;
        if (h >= 3) fix[3] = fixed[n-12][3];
        if (h == 4) fix[4] = fixed[n-16][4];
        Word s = 0, four = 1;
        for (int j = 1; j <= h; ++j) {
            four *= 4;
            s = (s + choose(h,j)*four*(fix[j]%mod))%mod;
        }
        int r = (mod-static_cast<int>(s))%mod;
        std::cout << "P("<< n << ") mod " << mod << " = " << r << '\n';
        if (n < 20) assert(r == residue(P[n],mod));
        else assert(r == 219);
    }
    for (int n = 14; n <= 20; ++n) {
        int q = n-12;
        Word both = (residue(P[q],49) + 126*(G[q-1]%49))%49;
        int r = (49 - (12*residue(P[n-6],49) + 36*both)%49)%49;
        if (n < 20) assert(r == residue(P[n],49));
        else { assert(r==3); std::cout<<"P(20) mod 49 = "<<r<<'\n'; }
    }
    Word old_mod = 670442572800ULL, old_res = 613844017419ULL;
    int matches = 0;
    for (int k = 0; k < 175; ++k) {
        Word x = old_res+k*old_mod;
        if (x%49 == 3 && x%625 == 219) {
            ++matches;
            std::cout << "P(20) = " << x << " mod " << 175*old_mod << '\n';
        }
    }
    assert(matches == 1);
}
