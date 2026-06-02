#include <cstdio>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <chrono>
#include <random>
#include <cstring>
#include <queue>
#include <tuple>
using namespace std;

static int W, H, WORDS;
static vector<uint64_t> Urow, Vrow;
static vector<uint8_t> Uflag;     // 1 if cell in U
static vector<uint16_t> cnt;      // coverage multiplicity
static long long sd;              // current symmetric-difference area (unit cells)

static chrono::steady_clock::time_point T0;
static inline double elapsed() {
    return chrono::duration<double>(chrono::steady_clock::now() - T0).count();
}
static double TLIM = 4.6;

struct Box { int x0, x1, y0, y1; };

static inline long long rangePop(const uint64_t* row, int x0, int x1) {
    if (x0 >= x1) return 0;
    int w0 = x0 >> 6, w1 = (x1 - 1) >> 6;
    if (w0 == w1) {
        uint64_t m = (~0ULL << (x0 & 63)) & (~0ULL >> (63 - ((x1 - 1) & 63)));
        return __builtin_popcountll(row[w0] & m);
    }
    long long s = __builtin_popcountll(row[w0] & (~0ULL << (x0 & 63)));
    for (int w = w0 + 1; w < w1; w++) s += __builtin_popcountll(row[w]);
    s += __builtin_popcountll(row[w1] & (~0ULL >> (63 - ((x1 - 1) & 63))));
    return s;
}
static inline void setRange(uint64_t* row, int x0, int x1) {
    if (x0 >= x1) return;
    int w0 = x0 >> 6, w1 = (x1 - 1) >> 6;
    if (w0 == w1) { row[w0] |= (~0ULL << (x0 & 63)) & (~0ULL >> (63 - ((x1 - 1) & 63))); return; }
    row[w0] |= (~0ULL << (x0 & 63));
    for (int w = w0 + 1; w < w1; w++) row[w] = ~0ULL;
    row[w1] |= (~0ULL >> (63 - ((x1 - 1) & 63)));
}

// area of bbox cells NOT covered by V (used during merge; V grows monotonically)
static inline long long areaOutsideV(int x0, int x1, int y0, int y1) {
    long long s = 0;
    long long wcol = x1 - x0;
    const uint64_t* base = Vrow.data();
    for (int y = y0; y < y1; y++)
        s += wcol - rangePop(base + (size_t)y * WORDS, x0, x1);
    return s;
}

static inline void del_box(const Box& b) {
    for (int y = b.y0; y < b.y1; y++) {
        size_t base = (size_t)y * W;
        uint16_t* c = &cnt[base];
        const uint8_t* u = &Uflag[base];
        for (int x = b.x0; x < b.x1; x++)
            if (--c[x] == 0) sd += u[x] ? 1 : -1;
    }
}
static inline void add_box(const Box& b) {
    for (int y = b.y0; y < b.y1; y++) {
        size_t base = (size_t)y * W;
        uint16_t* c = &cnt[base];
        const uint8_t* u = &Uflag[base];
        for (int x = b.x0; x < b.x1; x++)
            if (c[x]++ == 0) sd += u[x] ? -1 : 1;
    }
}

// edge-descent: grow/shrink each edge of b while it reduces sd. count & sd updated.
static void edge_opt(Box& b) {
    bool changed = true;
    while (changed) {
        changed = false;
        // LEFT grow
        while (b.x0 > 0) {
            int x = b.x0 - 1; long long g = 0;
            for (int y = b.y0; y < b.y1; y++) {
                size_t c = (size_t)y * W + x;
                if (cnt[c] == 0) g += Uflag[c] ? 1 : -1;
            }
            if (g > 0) { Box s{x, x + 1, b.y0, b.y1}; add_box(s); b.x0 = x; changed = true; }
            else break;
        }
        // LEFT shrink
        while (b.x1 - b.x0 > 1) {
            int x = b.x0; long long loss = 0;
            for (int y = b.y0; y < b.y1; y++) {
                size_t c = (size_t)y * W + x;
                if (cnt[c] == 1) loss += Uflag[c] ? 1 : -1;
            }
            if (loss < 0) { Box s{x, x + 1, b.y0, b.y1}; del_box(s); b.x0 = x + 1; changed = true; }
            else break;
        }
        // RIGHT grow
        while (b.x1 < W) {
            int x = b.x1; long long g = 0;
            for (int y = b.y0; y < b.y1; y++) {
                size_t c = (size_t)y * W + x;
                if (cnt[c] == 0) g += Uflag[c] ? 1 : -1;
            }
            if (g > 0) { Box s{x, x + 1, b.y0, b.y1}; add_box(s); b.x1 = x + 1; changed = true; }
            else break;
        }
        // RIGHT shrink
        while (b.x1 - b.x0 > 1) {
            int x = b.x1 - 1; long long loss = 0;
            for (int y = b.y0; y < b.y1; y++) {
                size_t c = (size_t)y * W + x;
                if (cnt[c] == 1) loss += Uflag[c] ? 1 : -1;
            }
            if (loss < 0) { Box s{x, x + 1, b.y0, b.y1}; del_box(s); b.x1 = x; changed = true; }
            else break;
        }
        // BOTTOM grow
        while (b.y0 > 0) {
            int y = b.y0 - 1; long long g = 0;
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++)
                if (cnt[base + x] == 0) g += Uflag[base + x] ? 1 : -1;
            if (g > 0) { Box s{b.x0, b.x1, y, y + 1}; add_box(s); b.y0 = y; changed = true; }
            else break;
        }
        // BOTTOM shrink
        while (b.y1 - b.y0 > 1) {
            int y = b.y0; long long loss = 0;
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++)
                if (cnt[base + x] == 1) loss += Uflag[base + x] ? 1 : -1;
            if (loss < 0) { Box s{b.x0, b.x1, y, y + 1}; del_box(s); b.y0 = y + 1; changed = true; }
            else break;
        }
        // TOP grow
        while (b.y1 < H) {
            int y = b.y1; long long g = 0;
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++)
                if (cnt[base + x] == 0) g += Uflag[base + x] ? 1 : -1;
            if (g > 0) { Box s{b.x0, b.x1, y, y + 1}; add_box(s); b.y1 = y + 1; changed = true; }
            else break;
        }
        // TOP shrink
        while (b.y1 - b.y0 > 1) {
            int y = b.y1 - 1; long long loss = 0;
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++)
                if (cnt[base + x] == 1) loss += Uflag[base + x] ? 1 : -1;
            if (loss < 0) { Box s{b.x0, b.x1, y, y + 1}; del_box(s); b.y1 = y; changed = true; }
            else break;
        }
    }
}

// max-sum rectangle within window (weights: uncovered cell -> +1 if U else -1; covered -> 0)
static bool maxsum_window(int wx0, int wx1, int wy0, int wy1, Box& out, int capR = 320, int capW = 320) {
    if (wx1 - wx0 > capW) { int m = (wx0 + wx1) / 2; wx0 = m - capW / 2; wx1 = wx0 + capW; }
    if (wy1 - wy0 > capR) { int m = (wy0 + wy1) / 2; wy0 = m - capR / 2; wy1 = wy0 + capR; }
    if (wx0 < 0) wx0 = 0; if (wy0 < 0) wy0 = 0;
    if (wx1 > W) wx1 = W; if (wy1 > H) wy1 = H;
    int rows = wy1 - wy0, width = wx1 - wx0;
    if (rows <= 0 || width <= 0) return false;
    static vector<int> Wt;
    Wt.assign((size_t)rows * width, 0);
    for (int r = 0; r < rows; r++) {
        size_t base = (size_t)(wy0 + r) * W;
        int* wr = &Wt[(size_t)r * width];
        for (int xi = 0; xi < width; xi++) {
            size_t c = base + wx0 + xi;
            wr[xi] = cnt[c] ? 0 : (Uflag[c] ? 1 : -1);
        }
    }
    long long best = -1; int bx0 = 0, bx1 = 1, by0 = 0, by1 = 1;
    vector<long long> col(width);
    for (int top = 0; top < rows; top++) {
        fill(col.begin(), col.end(), 0LL);
        for (int bot = top; bot < rows; bot++) {
            const int* wr = &Wt[(size_t)bot * width];
            for (int xi = 0; xi < width; xi++) col[xi] += wr[xi];
            long long cur = 0; int cs = 0; long long b1 = -1; int bs = 0, be = 0;
            for (int xi = 0; xi < width; xi++) {
                if (cur <= 0) { cur = col[xi]; cs = xi; }
                else cur += col[xi];
                if (cur > b1) { b1 = cur; bs = cs; be = xi; }
            }
            if (b1 > best) { best = b1; bx0 = bs; bx1 = be + 1; by0 = top; by1 = bot + 1; }
        }
    }
    out = Box{wx0 + bx0, wx0 + bx1, wy0 + by0, wy0 + by1};
    return true;
}

static vector<Box> boxes;
static int K;

// largest all-1 rectangle in mask `ok` (1 = uncovered-U cell). histogram+stack, O(W*H).
static bool largestRect(const vector<uint8_t>& ok, Box& out) {
    static vector<int> heights;
    heights.assign(W, 0);
    static vector<int> st;
    long long best = 0; Box br{0, 0, 0, 0};
    for (int y = 0; y < H; y++) {
        size_t base = (size_t)y * W;
        for (int x = 0; x < W; x++)
            heights[x] = ok[base + x] ? heights[x] + 1 : 0;
        // largest rectangle in histogram
        st.clear();
        for (int x = 0; x <= W; x++) {
            int h = (x < W) ? heights[x] : 0;
            int start = x;
            while (!st.empty() && heights[st.back()] >= h) {
                int idx = st.back(); st.pop_back();
                int hh = heights[idx];
                int left = st.empty() ? 0 : st.back() + 1;
                long long area = (long long)hh * (x - left);
                if (area > best) { best = area; br = Box{left, x, y - hh + 1, y + 1}; }
                start = idx;
            }
            st.push_back(x);
        }
    }
    out = br;
    return best > 0;
}

// build a maximal-rectangle cover (V subset of U): K largest rectangles inside U.
static vector<Box> buildCover(double budget_until) {
    vector<uint8_t> ok = Uflag;  // 1 = uncovered-U
    vector<Box> res;
    for (int i = 0; i < K; i++) {
        if (elapsed() > budget_until) break;
        Box b;
        if (!largestRect(ok, b)) break;
        res.push_back(b);
        for (int y = b.y0; y < b.y1; y++) {
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++) ok[base + x] = 0;
        }
    }
    // fill remaining slots with tiny in-U cells (polish will grow them)
    if ((int)res.size() < K) {
        // collect some U cells
        for (int y = 0; y < H && (int)res.size() < K; y++) {
            size_t base = (size_t)y * W;
            for (int x = 0; x < W && (int)res.size() < K; x++)
                if (Uflag[base + x]) res.push_back(Box{x, x + 1, y, y + 1});
        }
    }
    while ((int)res.size() < K) res.push_back(res.empty() ? Box{0, 1, 0, 1} : res[0]);
    return res;
}

static void buildCountFrom(const vector<Box>& bs) {
    memset(cnt.data(), 0, cnt.size() * sizeof(uint16_t));
    for (auto& b : bs)
        for (int y = b.y0; y < b.y1; y++) {
            size_t base = (size_t)y * W;
            for (int x = b.x0; x < b.x1; x++) cnt[base + x]++;
        }
    sd = 0;
    size_t tot = (size_t)W * H;
    for (size_t c = 0; c < tot; c++)
        if ((cnt[c] > 0) != (bool)Uflag[c]) sd++;
}

static void descendAll_until(double until) {
    for (int pass = 0; pass < 8; pass++) {
        if (elapsed() > until) return;
        long long before = sd;
        for (int k = 0; k < K; k++) {
            if ((k & 31) == 0 && elapsed() > until) return;
            edge_opt(boxes[k]);
        }
        if (sd >= before) break;
    }
}

// revert-based: re-place box k as the best rectangle in a window around it
static void replaceBox(int k, int margin) {
    Box old = boxes[k];
    long long before = sd;
    del_box(old);
    Box r;
    if (!maxsum_window(old.x0 - margin, old.x1 + margin, old.y0 - margin, old.y1 + margin, r))
        r = old;
    add_box(r);
    if (sd < before) boxes[k] = r;
    else { del_box(r); add_box(old); }
}

static mt19937 rng(998244353);

static inline bool touchB(const Box& p, const Box& q) {
    return p.x0 <= q.x1 && q.x0 <= p.x1 && p.y0 <= q.y1 && q.y0 <= p.y1;
}

static long long usefulness(const Box& b) {
    long long s = 0;
    for (int y = b.y0; y < b.y1; y++) {
        size_t base = (size_t)y * W;
        for (int x = b.x0; x < b.x1; x++)
            if (cnt[base + x] == 1) s += Uflag[base + x] ? 1 : -1;
    }
    return s;
}

// relocate a useless box onto an uncovered-U cell
static void relocateMove() {
    int sample = min(K, 16);
    int kk = rng() % K; long long bc = usefulness(boxes[kk]);
    for (int t = 1; t < sample; t++) {
        int k = rng() % K; long long s = usefulness(boxes[k]);
        if (s < bc) { bc = s; kk = k; }
    }
    Box old = boxes[kk];
    long long before = sd;
    del_box(old);
    // find an uncovered-U cell
    int sx = -1, sy = -1;
    for (int t = 0; t < 60; t++) {
        int y = rng() % H, x = rng() % W;
        size_t c = (size_t)y * W + x;
        if (Uflag[c] && cnt[c] == 0) { sx = x; sy = y; break; }
    }
    if (sx < 0) { add_box(old); return; }
    Box nb{sx, sx + 1, sy, sy + 1};
    add_box(nb);
    edge_opt(nb);
    if (sd < before) boxes[kk] = nb;
    else { del_box(nb); add_box(old); }
}

// repartition two adjacent boxes into two fresh max-sum rectangles
static void repartitionMove() {
    int sample = min(K, 16);
    int k1 = rng() % K; long long bc = usefulness(boxes[k1]);
    for (int t = 1; t < sample; t++) {
        int k = rng() % K; long long s = usefulness(boxes[k]);
        if (s < bc) { bc = s; k1 = k; }
    }
    int k2 = -1;
    for (int t = 0; t < 30; t++) { int k = rng() % K; if (k != k1 && touchB(boxes[k1], boxes[k])) { k2 = k; break; } }
    if (k2 < 0) for (int k = 0; k < K; k++) if (k != k1 && touchB(boxes[k1], boxes[k])) { k2 = k; break; }
    if (k2 < 0) k2 = (k1 + 1) % K;
    Box b1 = boxes[k1], b2 = boxes[k2];
    long long before = sd;
    del_box(b1); del_box(b2);
    int wx0 = min(b1.x0, b2.x0), wx1 = max(b1.x1, b2.x1);
    int wy0 = min(b1.y0, b2.y0), wy1 = max(b1.y1, b2.y1);
    Box r1, r2;
    if (!maxsum_window(wx0, wx1, wy0, wy1, r1)) r1 = b1;
    add_box(r1);
    if (!maxsum_window(wx0, wx1, wy0, wy1, r2)) r2 = b2;
    add_box(r2);
    if (sd < before) { boxes[k1] = r1; boxes[k2] = r2; }
    else { del_box(r1); del_box(r2); add_box(b1); add_box(b2); }
}

// Large-neighborhood search: remove R least-useful boxes, re-insert them as the
// largest rectangles filling the current gaps (rebalances fp/fn, escapes optima).
static vector<uint8_t> gapmask;
static void ruinRecreate(int R) {
    vector<int> idx;
    vector<Box> orig;
    vector<char> chosen(K, 0);
    for (int r = 0; r < R; r++) {
        int bk = -1; long long bv = 0;
        for (int t = 0; t < 8; t++) {
            int k = rng() % K;
            if (chosen[k]) continue;
            long long u = usefulness(boxes[k]);
            if (bk < 0 || u < bv) { bv = u; bk = k; }
        }
        if (bk < 0) break;
        chosen[bk] = 1; idx.push_back(bk); orig.push_back(boxes[bk]); del_box(boxes[bk]);
    }
    size_t tot = (size_t)W * H;
    gapmask.resize(tot);
    for (size_t c = 0; c < tot; c++) gapmask[c] = (Uflag[c] && cnt[c] == 0) ? 1 : 0;
    for (size_t r = 0; r < idx.size(); r++) {
        int id = idx[r];
        Box b;
        if (elapsed() > TLIM) { b = orig[r]; }   // hard stop: restore original
        else if (largestRect(gapmask, b)) {
            for (int y = b.y0; y < b.y1; y++) {
                size_t base = (size_t)y * W;
                for (int x = b.x0; x < b.x1; x++) gapmask[base + x] = 0;
            }
        } else {
            b = orig[r];
        }
        add_box(b); boxes[id] = b;
    }
}

// cross-cluster reallocation: free a box via a cheap merge, spend it on a beneficial
// split elsewhere. Net box count unchanged; only executed if it lowers sd.
static inline long long boxArea(const Box& b) { return (long long)(b.x1 - b.x0) * (b.y1 - b.y0); }

static void mergeSplitMove() {
    long long before = sd;
    int S = min(K, 18);
    const long long AREA_CAP = 9000;  // only reshape small-cluster boxes (cheap, where alloc issues live)
    // cheapest merge of a touching pair (both small)
    int bi = -1, bj = -1; long long bestMergeCost = (1LL << 62);
    for (int t = 0; t < S; t++) {
        int i = rng() % K;
        if (boxArea(boxes[i]) > AREA_CAP) continue;
        int j = -1;
        for (int u = 0; u < 20; u++) { int c = rng() % K; if (c != i && boxArea(boxes[c]) <= AREA_CAP && touchB(boxes[i], boxes[c])) { j = c; break; } }
        if (j < 0) continue;
        Box bi0 = boxes[i], bj0 = boxes[j];
        Box bb{min(bi0.x0, bj0.x0), max(bi0.x1, bj0.x1), min(bi0.y0, bj0.y0), max(bi0.y1, bj0.y1)};
        del_box(bi0); del_box(bj0); add_box(bb);
        long long cost = sd - before;
        del_box(bb); add_box(bi0); add_box(bj0);
        if (cost < bestMergeCost) { bestMergeCost = cost; bi = i; bj = j; }
    }
    if (bi < 0) return;
    // best split of a small box into two max-sum rectangles
    int bk = -1; long long bestSplitGain = 1; Box br1{0,0,0,0}, br2{0,0,0,0};
    for (int t = 0; t < S; t++) {
        int k = rng() % K; if (k == bi || k == bj) continue;
        if (boxArea(boxes[k]) > AREA_CAP) continue;
        Box old = boxes[k];
        del_box(old);
        Box r1; if (!maxsum_window(old.x0 - 8, old.x1 + 8, old.y0 - 8, old.y1 + 8, r1)) r1 = old;
        add_box(r1);
        Box r2; if (!maxsum_window(old.x0 - 8, old.x1 + 8, old.y0 - 8, old.y1 + 8, r2)) r2 = old;
        add_box(r2);
        long long gain = before - sd;
        del_box(r1); del_box(r2); add_box(old);
        if (gain > bestSplitGain) { bestSplitGain = gain; bk = k; br1 = r1; br2 = r2; }
    }
    if (bk < 0 || bestSplitGain <= bestMergeCost) return;
    // execute combined move
    Box obi = boxes[bi], obj = boxes[bj], obk = boxes[bk];
    Box bb{min(obi.x0, obj.x0), max(obi.x1, obj.x1), min(obi.y0, obj.y0), max(obi.y1, obj.y1)};
    del_box(obi); del_box(obj); del_box(obk);
    add_box(bb); add_box(br1); add_box(br2);
    boxes[bi] = bb; boxes[bk] = br1; boxes[bj] = br2;
    if (sd >= before) {  // safety revert
        del_box(bb); del_box(br1); del_box(br2);
        add_box(obi); add_box(obj); add_box(obk);
        boxes[bi] = obi; boxes[bj] = obj; boxes[bk] = obk;
    }
}

static void polish(double until) {
    descendAll_until(until);
    vector<Box> best = boxes;
    long long bestsd = sd;
    int margin = 60;
    while (elapsed() < until && bestsd > 0) {
        long long before = sd;
        for (int k = 0; k < K; k++) {
            if ((k & 15) == 0 && elapsed() > until) break;
            replaceBox(k, margin);
        }
        if (elapsed() > until) break;
        descendAll_until(until);
        int batch = K * 2;
        for (int it = 0; it < batch; it++) {
            if ((it & 31) == 0 && elapsed() > until) break;
            if (rng() & 1) relocateMove();
            else repartitionMove();
        }
        // bounded cross-cluster reallocation (fixed count, independent of K)
        int msN = min(K, 24);
        for (int it = 0; it < msN; it++) {
            if ((it & 7) == 0 && elapsed() > until) break;
            mergeSplitMove();
        }
        descendAll_until(until);
        if (sd < bestsd) { bestsd = sd; best = boxes; }
        if (sd >= before && elapsed() < until - 0.25) {   // converged -> LNS kick
            int R = K / 12; if (R < 2) R = 2; if (R > 16) R = 16;
            ruinRecreate(R);
            descendAll_until(until);
            if (sd < bestsd) { bestsd = sd; best = boxes; }
            else if (sd > bestsd + bestsd / 16) { boxes = best; buildCountFrom(best); }
        }
    }
    boxes = best;
    sd = bestsd;
}

static inline bool edgeAdj2(const Box& a, const Box& b) {
    bool xs = a.x0 < b.x1 && b.x0 < a.x1;
    bool ys = a.y0 < b.y1 && b.y0 < a.y1;
    bool xt = a.x0 <= b.x1 && b.x0 <= a.x1;
    bool yt = a.y0 <= b.y1 && b.y0 <= a.y1;
    return (xs && yt) || (ys && xt);
}

// exact best-m cover (m in 1..3) of union(rects), on a tiny compressed grid.
// returns m boxes (shifted coords) and sets outSd (symdiff) and outAreaU; empty if too big.
static vector<Box> bestCover(const vector<Box>& rects, int m, long long& outSd, long long& outAreaU) {
    outSd = -1; outAreaU = 0;
    vector<int> xv, yv;
    for (auto& r : rects) { xv.push_back(r.x0); xv.push_back(r.x1); yv.push_back(r.y0); yv.push_back(r.y1); }
    sort(xv.begin(), xv.end()); xv.erase(unique(xv.begin(), xv.end()), xv.end());
    sort(yv.begin(), yv.end()); yv.erase(unique(yv.begin(), yv.end()), yv.end());
    int nx = (int)xv.size() - 1, ny = (int)yv.size() - 1;
    if (nx < 1 || ny < 1) return {};
    int cells = nx * ny;
    if (cells > 64) return {};
    vector<long long> area(cells);
    for (int i = 0; i < nx; i++)
        for (int j = 0; j < ny; j++)
            area[i * ny + j] = (long long)(xv[i + 1] - xv[i]) * (yv[j + 1] - yv[j]);
    uint64_t U = 0;
    for (auto& r : rects) {
        int a = (int)(lower_bound(xv.begin(), xv.end(), r.x0) - xv.begin());
        int b = (int)(lower_bound(xv.begin(), xv.end(), r.x1) - xv.begin());
        int c = (int)(lower_bound(yv.begin(), yv.end(), r.y0) - yv.begin());
        int d = (int)(lower_bound(yv.begin(), yv.end(), r.y1) - yv.begin());
        for (int i = a; i < b; i++) for (int j = c; j < d; j++) U |= (1ULL << (i * ny + j));
    }
    long long aU = 0; { uint64_t t = U; while (t) { int k = __builtin_ctzll(t); aU += area[k]; t &= t - 1; } }
    outAreaU = aU;
    vector<uint64_t> cm; vector<Box> crect;
    for (int a = 0; a < nx; a++) for (int b = a + 1; b <= nx; b++)
        for (int c = 0; c < ny; c++) for (int d = c + 1; d <= ny; d++) {
            uint64_t mm = 0;
            for (int i = a; i < b; i++) for (int j = c; j < d; j++) mm |= (1ULL << (i * ny + j));
            cm.push_back(mm); crect.push_back(Box{xv[a], xv[b], yv[c], yv[d]});
        }
    int nc = (int)cm.size();
    if (nc > 420) return {};
    if (m == 3 && nc > 110) return {};
    if (m == 4 && nc > 60) return {};
    if (m == 5 && nc > 42) return {};
    if (m > 5) return {};
    auto sdOf = [&](uint64_t cov) {
        long long s = 0; uint64_t diff = U ^ cov;
        while (diff) { int k = __builtin_ctzll(diff); s += area[k]; diff &= diff - 1; }
        return s;
    };
    if (m == 1) {
        long long best = (1LL << 62); int bi = 0;
        for (int i = 0; i < nc; i++) { long long s = sdOf(cm[i]); if (s < best) { best = s; bi = i; } }
        outSd = best; return { crect[bi] };
    }
    if (m == 2) {
        long long best = (1LL << 62); int bi = 0, bj = 0;
        for (int i = 0; i < nc; i++) for (int j = i; j < nc; j++) {
            long long s = sdOf(cm[i] | cm[j]); if (s < best) { best = s; bi = i; bj = j; }
        }
        outSd = best; return { crect[bi], crect[bj] };
    }
    if (m == 3) {
        long long best = (1LL << 62); int bi = 0, bj = 0, bk = 0;
        for (int i = 0; i < nc; i++) for (int j = i; j < nc; j++) {
            uint64_t ij = cm[i] | cm[j];
            for (int k = j; k < nc; k++) { long long s = sdOf(ij | cm[k]); if (s < best) { best = s; bi = i; bj = j; bk = k; } }
        }
        outSd = best; return { crect[bi], crect[bj], crect[bk] };
    }
    if (m == 4) {
        long long best = (1LL << 62); int b0 = 0, b1 = 0, b2 = 0, b3 = 0;
        for (int i = 0; i < nc; i++) for (int j = i; j < nc; j++) { uint64_t ij = cm[i] | cm[j];
            for (int k = j; k < nc; k++) { uint64_t ijk = ij | cm[k];
                for (int l = k; l < nc; l++) { long long s = sdOf(ijk | cm[l]); if (s < best) { best = s; b0 = i; b1 = j; b2 = k; b3 = l; } } } }
        outSd = best; return { crect[b0], crect[b1], crect[b2], crect[b3] };
    }
    // m == 5
    long long best = (1LL << 62); int b0 = 0, b1 = 0, b2 = 0, b3 = 0, b4 = 0;
    for (int i = 0; i < nc; i++) for (int j = i; j < nc; j++) { uint64_t ij = cm[i] | cm[j];
        for (int k = j; k < nc; k++) { uint64_t ijk = ij | cm[k];
            for (int l = k; l < nc; l++) { uint64_t ijkl = ijk | cm[l];
                for (int p = l; p < nc; p++) { long long s = sdOf(ijkl | cm[p]); if (s < best) { best = s; b0 = i; b1 = j; b2 = k; b3 = l; b4 = p; } } } } }
    outSd = best; return { crect[b0], crect[b1], crect[b2], crect[b3], crect[b4] };
}

// Decompose into clusters, assign each output box, and replace small clusters' boxes
// with their exact best-m cover (accepted only if global sd improves -> never regresses).
static void refineClusters(const vector<Box>& in) {
    int N = (int)in.size();
    vector<int> par(N); for (int i = 0; i < N; i++) par[i] = i;
    auto find = [&](int a) { while (par[a] != a) { par[a] = par[par[a]]; a = par[a]; } return a; };
    vector<int> ord(N); for (int i = 0; i < N; i++) ord[i] = i;
    sort(ord.begin(), ord.end(), [&](int a, int b) { return in[a].x0 < in[b].x0; });
    for (int a = 0; a < N; a++) { const Box& ba = in[ord[a]];
        for (int b = a + 1; b < N; b++) { const Box& bb = in[ord[b]]; if (bb.x0 > ba.x1) break;
            if (edgeAdj2(ba, bb)) { int ra = find(ord[a]), rb = find(ord[b]); if (ra != rb) par[ra] = rb; } } }
    vector<int> rmap(N, -1), cid(N); int C = 0;
    for (int i = 0; i < N; i++) { int r = find(i); if (rmap[r] < 0) rmap[r] = C++; cid[i] = rmap[r]; }
    vector<vector<int>> clRects(C);
    for (int i = 0; i < N; i++) clRects[cid[i]].push_back(i);
    int Kk = (int)boxes.size();
    vector<vector<int>> clBoxes(C);
    vector<long long> ov(C);
    for (int bi = 0; bi < Kk; bi++) {
        const Box& B = boxes[bi];
        fill(ov.begin(), ov.end(), 0LL);
        for (int i = 0; i < N; i++) {
            const Box& r = in[i];
            long long oxv = min(B.x1, r.x1) - max(B.x0, r.x0); if (oxv <= 0) continue;
            long long oyv = min(B.y1, r.y1) - max(B.y0, r.y0); if (oyv <= 0) continue;
            ov[cid[i]] += oxv * oyv;
        }
        int bc = 0; long long bo = -1;
        for (int c = 0; c < C; c++) if (ov[c] > bo) { bo = ov[c]; bc = c; }
        clBoxes[bc].push_back(bi);
    }
    // ---- precompute exact best-m (m=1..3) for small "flexible" clusters ----
    long long sd0 = sd;
    vector<Box> boxes0 = boxes;
    const int MM = 5;
    vector<long long> fsd(C * 6, -1);          // fsd[c*6+m] = best symdiff with m boxes
    vector<vector<Box>> fb(C * 6);             // fb[c*6+m]  = the m boxes
    vector<char> flex(C, 0);
    vector<int> mcur(C, 0);
    for (int c = 0; c < C; c++) {
        int m = (int)clBoxes[c].size(); mcur[c] = m;
        if (m < 1 || m > MM) continue;
        vector<Box> R; for (int ri : clRects[c]) R.push_back(in[ri]);
        long long aU = 0; bool ok = true;
        for (int mm = 1; mm <= MM; mm++) {
            long long su, au; vector<Box> bb = bestCover(R, mm, su, au);
            if (mm == 1) aU = au;
            if ((int)bb.size() == mm) { fsd[c * 6 + mm] = su; fb[c * 6 + mm] = bb; }
            else if (mm <= m) ok = false;   // need at least up to current m
        }
        if (ok && fsd[c * 6 + 1] >= 0) { flex[c] = 1; fsd[c * 6 + 0] = aU; }
    }
    // ---- marginal-gain reallocation among flexible clusters (conserves total boxes) ----
    auto removeCost = [&](int c) -> long long {           // cost of going m->m-1
        int m = mcur[c]; if (m < 1) return (1LL << 62);
        long long lo = fsd[c * 6 + (m - 1)]; if (lo < 0) return (1LL << 62);
        return lo - fsd[c * 6 + m];
    };
    auto addGain = [&](int c) -> long long {              // gain of going m->m+1
        int m = mcur[c]; if (m >= MM) return -1;
        long long hi = fsd[c * 6 + (m + 1)]; if (hi < 0) return -1;
        return fsd[c * 6 + m] - hi;
    };
    for (int iter = 0; iter < 4 * C + 8; iter++) {
        int hi = -1, lo = -1; long long bg = 0, bc = (1LL << 62);
        for (int c = 0; c < C; c++) {
            if (!flex[c]) continue;
            long long g = addGain(c); if (g > bg) { bg = g; hi = c; }
            long long cc = removeCost(c); if (cc < bc) { bc = cc; lo = c; }
        }
        if (hi < 0 || lo < 0 || hi == lo || bg <= bc) break;
        mcur[hi]++; mcur[lo]--;
    }
    // ---- apply: redistribute flexible clusters' box slots to their new allocations ----
    vector<int> pool;
    for (int c = 0; c < C; c++) if (flex[c]) for (int bi : clBoxes[c]) pool.push_back(bi);
    int idx = 0;
    for (int c = 0; c < C; c++) {
        if (!flex[c]) continue;
        int m = mcur[c];
        if (m >= 1 && m <= MM) {
            const vector<Box>& nb = fb[c * 6 + m];
            for (int t = 0; t < m && idx < (int)pool.size(); t++) boxes[pool[idx++]] = nb[t];
        }
    }
    // leftover slots (clusters dropped to 0 free their slots) -> harmless duplicate inside U
    while (idx < (int)pool.size()) { int s = pool[idx]; if (idx > 0) boxes[s] = boxes[pool[0]]; idx++; }
    // ---- safety: accept only if global symdiff improved ----
    buildCountFrom(boxes);
    if (sd > sd0) { boxes = boxes0; buildCountFrom(boxes); }
}

int main(int argc, char** argv) {
    T0 = chrono::steady_clock::now();
    if (argc > 1) TLIM = atof(argv[1]);
    if (argc > 2) rng.seed((unsigned long)atoll(argv[2]));
    int N;
    if (scanf("%d %d", &N, &K) != 2) return 0;
    vector<int> X1(N), Y1(N), X2(N), Y2(N);
    int minx = 1 << 30, miny = 1 << 30, maxx = -(1 << 30), maxy = -(1 << 30);
    for (int i = 0; i < N; i++) {
        scanf("%d %d %d %d", &X1[i], &Y1[i], &X2[i], &Y2[i]);
        minx = min(minx, X1[i]); miny = min(miny, Y1[i]);
        maxx = max(maxx, X2[i]); maxy = max(maxy, Y2[i]);
    }
    // K >= N: output all inputs padded
    if (K >= N) {
        for (int i = 0; i < K; i++) {
            int j = i < N ? i : 0;
            printf("%d %d %d %d\n", X1[j], Y1[j], X2[j], Y2[j]);
        }
        return 0;
    }
    W = maxx - minx; H = maxy - miny;
    if (W <= 0 || H <= 0) {
        for (int i = 0; i < K; i++) { int j = i < N ? i : 0; printf("%d %d %d %d\n", X1[j], Y1[j], X2[j], Y2[j]); }
        return 0;
    }
    WORDS = (W + 63) >> 6;

    vector<Box> in(N);
    for (int i = 0; i < N; i++) in[i] = Box{X1[i] - minx, X2[i] - minx, Y1[i] - miny, Y2[i] - miny};

    // build U
    Urow.assign((size_t)H * WORDS, 0);
    for (int i = 0; i < N; i++)
        for (int y = in[i].y0; y < in[i].y1; y++)
            setRange(&Urow[(size_t)y * WORDS], in[i].x0, in[i].x1);
    Uflag.assign((size_t)W * H, 0);
    long long areaU = 0;
    for (int y = 0; y < H; y++) {
        const uint64_t* row = &Urow[(size_t)y * WORDS];
        size_t base = (size_t)y * W;
        for (int x = 0; x < W; x++) {
            uint8_t b = (row[x >> 6] >> (x & 63)) & 1;
            Uflag[base + x] = b;
            areaU += b;
        }
    }
    if (areaU == 0) {
        for (int i = 0; i < K; i++) { int j = i < N ? i : 0; printf("%d %d %d %d\n", X1[j], Y1[j], X2[j], Y2[j]); }
        return 0;
    }

    // ---- greedy merge (V grows monotonically) ----
    Vrow = Urow;
    boxes = in;
    vector<char> alive(N, 1);
    int curN = N;
    const int CAP = 24;

    typedef tuple<long long, int, int> HE;
    priority_queue<HE, vector<HE>, greater<HE>> pq;
    auto cost = [&](int i, int j) {
        const Box& a = boxes[i]; const Box& b = boxes[j];
        int x0 = min(a.x0, b.x0), x1 = max(a.x1, b.x1), y0 = min(a.y0, b.y0), y1 = max(a.y1, b.y1);
        return areaOutsideV(x0, x1, y0, y1);
    };
    {
        vector<int> ord(N);
        for (int i = 0; i < N; i++) ord[i] = i;
        sort(ord.begin(), ord.end(), [&](int a, int b) { return boxes[a].x0 < boxes[b].x0; });
        for (int a = 0; a < N; a++) {
            const Box& ba = boxes[ord[a]];
            int c = 0;
            for (int b = a + 1; b < N; b++) {
                const Box& bb = boxes[ord[b]];
                if (bb.x0 > ba.x1) break;
                if (ba.y0 <= bb.y1 && bb.y0 <= ba.y1) {
                    pq.push(HE(cost(ord[a], ord[b]), ord[a], ord[b]));
                    if (++c >= CAP) break;
                }
            }
        }
    }
    auto pushFor = [&](int id) {
        const Box& b = boxes[id]; int c = 0;
        for (int k = 0; k < (int)boxes.size(); k++) {
            if (k == id || !alive[k]) continue;
            if (touchB(b, boxes[k])) { pq.push(HE(cost(id, k), id, k)); if (++c >= CAP) break; }
        }
    };
    long long mergeIter = 0;
    while (curN > K && !pq.empty()) {
        if ((++mergeIter & 1023) == 0 && elapsed() > 1.6) break;  // fast-reduce handles the rest
        auto [c, i, j] = pq.top(); pq.pop();
        if (!alive[i] || !alive[j]) continue;
        long long cur = cost(i, j);
        if (cur > c) { pq.push(HE(cur, i, j)); continue; }
        Box a = boxes[i], b = boxes[j];
        Box nb{min(a.x0, b.x0), max(a.x1, b.x1), min(a.y0, b.y0), max(a.y1, b.y1)};
        for (int y = nb.y0; y < nb.y1; y++) setRange(&Vrow[(size_t)y * WORDS], nb.x0, nb.x1);
        alive[i] = alive[j] = 0;
        boxes.push_back(nb); alive.push_back(1);
        int id = (int)boxes.size() - 1;
        curN--;
        if (curN > K) pushFor(id);
    }
    vector<Box> fin;
    for (int k = 0; k < (int)boxes.size(); k++) if (alive[k]) fin.push_back(boxes[k]);
    // fast safety-net reduction
    while ((int)fin.size() > K) {
        sort(fin.begin(), fin.end(), [](const Box& p, const Box& q) {
            if ((p.x0 >> 3) != (q.x0 >> 3)) return (p.x0 >> 3) < (q.x0 >> 3);
            return p.y0 < q.y0;
        });
        int need = (int)fin.size() - K;
        int pairs = min((int)fin.size() / 2, need);
        vector<Box> merged;
        for (int t = 0; t < pairs; t++) {
            Box& p = fin[2 * t]; Box& q = fin[2 * t + 1];
            merged.push_back(Box{min(p.x0, q.x0), max(p.x1, q.x1), min(p.y0, q.y0), max(p.y1, q.y1)});
        }
        for (int t = 2 * pairs; t < (int)fin.size(); t++) merged.push_back(fin[t]);
        fin.swap(merged);
    }
    vector<Box> mergeBoxes = fin;
    while ((int)mergeBoxes.size() < K) mergeBoxes.push_back(mergeBoxes.empty() ? Box{0, 1, 0, 1} : mergeBoxes[0]);
    K = (int)mergeBoxes.size();
    Vrow.clear(); Vrow.shrink_to_fit(); Urow.clear(); Urow.shrink_to_fit();

    cnt.assign((size_t)W * H, 0);

    // ---- two constructions, polish both partially, then polish the winner fully ----
    double t_cover_build = min(TLIM - 0.2, elapsed() + 1.2);
    vector<Box> coverBoxes = buildCover(t_cover_build);
    double tb = elapsed();
    double t1 = tb + 0.40 * (TLIM - tb);
    double t2 = tb + 0.72 * (TLIM - tb);

    boxes = mergeBoxes;
    buildCountFrom(mergeBoxes);
    polish(t1);
    mergeBoxes = boxes;
    long long sdMerge = sd;

    boxes = coverBoxes;
    buildCountFrom(coverBoxes);
    polish(t2);
    long long sdCover = sd;

    if (sdMerge < sdCover) { boxes = mergeBoxes; buildCountFrom(mergeBoxes); }
    // else: boxes/count already hold the cover solution
    polish(TLIM);
    buildCountFrom(boxes);   // ensure cnt/sd are consistent with the chosen boxes
    refineClusters(in);

    // ---- output ----
    {
        vector<char> buf;
        char tmp[64];
        for (auto& b : boxes) {
            int n = snprintf(tmp, sizeof(tmp), "%d %d %d %d\n",
                             b.x0 + minx, b.y0 + miny, b.x1 + minx, b.y1 + miny);
            buf.insert(buf.end(), tmp, tmp + n);
        }
        fwrite(buf.data(), 1, buf.size(), stdout);
    }
    return 0;
}
