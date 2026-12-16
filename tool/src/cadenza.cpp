// Cadenza -- progressive profile-based multiple sequence alignment for proteins.
//
// Pipeline:
//   1. parse FASTA
//   2. k-mer distance matrix (parallel)
//   3. UPGMA guide tree
//   4. progressive alignment: profile x profile affine-gap dynamic programming
//   5. iterative refinement: remove one sequence, realign it against the
//      profile formed by the remaining sequences
//   6. write FASTA
//
// All code here is original; the only external data is the published
// BLOSUM62 substitution matrix (Henikoff & Henikoff 1992).

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <queue>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace {

// ---------------------------------------------------------------- constants

const int NAA = 20;
const char AACHARS[] = "ARNDCQEGHILKMFPSTWYV";

const int BL62[NAA][NAA] = {
    {4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0},
    {-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3},
    {-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3},
    {-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3},
    {0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1},
    {-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2},
    {-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2},
    {0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3},
    {-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3},
    {-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3},
    {-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1},
    {-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2},
    {-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1},
    {-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1},
    {-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2},
    {1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2},
    {0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0},
    {-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3},
    {-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1},
    {0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4}};

int gAmino[256];
float gBL[NAA][NAA];

const float NEG = -1e30f;
const float UNREACH = -1e29f;

// ---------------------------------------------------------------- utilities

struct SeqRec {
  std::string header;
  std::string seq;  // uppercase residues, no gaps
};

bool readFasta(const char *path, std::vector<SeqRec> &out) {
  FILE *fp = fopen(path, "r");
  if (!fp) return false;
  std::string line;
  char buf[65536];
  SeqRec cur;
  bool have = false;
  while (fgets(buf, sizeof(buf), fp)) {
    line = buf;
    while (!line.empty() && (line.back() == '\n' || line.back() == '\r'))
      line.pop_back();
    if (line.empty()) continue;
    if (line[0] == '>') {
      if (have) out.push_back(cur);
      cur = SeqRec();
      cur.header = line.substr(1);
      have = true;
    } else {
      if (!have) {
        fclose(fp);
        return false;
      }
      for (char c : line) {
        if (c == ' ' || c == '\t') continue;
        char u = (char)toupper((unsigned char)c);
        if (u == '-' || u == '.' || u == '*') continue;
        cur.seq.push_back(u);
      }
    }
  }
  if (have) out.push_back(cur);
  fclose(fp);
  return !out.empty();
}

bool writeAlignment(const char *path, const std::vector<SeqRec> &seqs,
                    const std::vector<std::string> &rows) {
  FILE *fp = fopen(path, "w");
  if (!fp) return false;
  for (size_t i = 0; i < seqs.size(); ++i) {
    fprintf(fp, ">%s\n", seqs[i].header.c_str());
    const std::string &r = rows[i];
    for (size_t p = 0; p < r.size(); p += 60)
      fprintf(fp, "%s\n", r.substr(p, 60).c_str());
  }
  fclose(fp);
  return true;
}

template <typename F>
void parallelFor(int nthreads, int n, F fn) {
  if (n <= 0) return;
  if (nthreads <= 1 || n == 1) {
    for (int i = 0; i < n; ++i) fn(i);
    return;
  }
  std::vector<std::thread> th;
  int nt = std::min(nthreads, n);
  std::atomic<int> next(0);
  for (int t = 0; t < nt; ++t) {
    th.emplace_back([&]() {
      for (;;) {
        int i = next.fetch_add(1);
        if (i >= n) break;
        fn(i);
      }
    });
  }
  for (auto &t : th) t.join();
}

// ---------------------------------------------------------------- profiles

// A profile is a set of aligned rows plus per-column residue frequencies.
struct Profile {
  int L = 0;         // number of columns
  int n = 0;         // number of rows
  std::vector<float> freq;   // L * NAA frequencies
  std::vector<float> frac;   // L: fraction of rows carrying a residue
};

void buildProfile(const std::vector<std::string> &rows, Profile &p) {
  p.n = (int)rows.size();
  p.L = rows.empty() ? 0 : (int)rows[0].size();
  p.freq.assign((size_t)p.L * NAA, 0.0f);
  p.frac.assign((size_t)p.L, 0.0f);
  for (const std::string &r : rows) {
    const size_t len = r.size();
    for (size_t c = 0; c < len; ++c) {
      unsigned char ch = (unsigned char)r[c];
      if (ch == '-') continue;
      int a = gAmino[ch];
      p.freq[(size_t)c * NAA + a] += 1.0f;
      p.frac[c] += 1.0f;
    }
  }
  if (p.n > 0) {
    float inv = 1.0f / (float)p.n;
    for (size_t i = 0; i < p.freq.size(); ++i) p.freq[i] *= inv;
    for (size_t i = 0; i < p.frac.size(); ++i) p.frac[i] *= inv;
  }
}

// Column frequency vectors for a profile restricted to a subset of columns.
struct ColFreq {
  std::vector<float> f;  // K * NAA
  std::vector<float> fr; // K
  int K = 0;
};

// Alignment path: 0 = match, 1 = insert from A, 2 = insert from B.
struct Path {
  std::vector<uint8_t> op;
  std::vector<int32_t> ai;  // A column index for match/insertA
  std::vector<int32_t> bi;  // B column index for match/insertB
};

// Core profile x profile alignment with affine gaps.
//
// Gap model: opening a gap in B opposite column i of A costs
// gapOpen * fracA[i], extending it costs gapExt * fracA[i]; frac is the
// fraction of A rows that carry a residue in that column.  The same rule
// applies symmetrically for gaps in A.  This makes the gap cost of a
// column proportional to the number of residue pairs that the gap really
// affects, which is the correct sum-of-pairs accounting.
//
// End gaps: a leading run of gap columns in either profile and a trailing
// run on either side are allowed (terminal extensions of single sequences
// must not shift the shared core).
void alignProfiles(const Profile &A, const Profile &B, double gapOpen,
                   double gapExt, Path &path) {
  const int L1 = A.L, L2 = B.L;
  path.op.clear();
  path.ai.clear();
  path.bi.clear();
  if (L1 == 0 || L2 == 0) {
    for (int i = 0; i < L1; ++i) {
      path.op.push_back(1);
      path.ai.push_back(i);
      path.bi.push_back(-1);
    }
    for (int j = 0; j < L2; ++j) {
      path.op.push_back(2);
      path.ai.push_back(-1);
      path.bi.push_back(j);
    }
    return;
  }

  // G[j] = BLOSUM * freqB[j]  (NAA values per column of B)
  std::vector<float> G((size_t)L2 * NAA, 0.0f);
  for (int j = 0; j < L2; ++j) {
    const float *fb = &B.freq[(size_t)j * NAA];
    float *gj = &G[(size_t)j * NAA];
    for (int x = 0; x < NAA; ++x) {
      const float *bx = gBL[x];
      float s = 0.0f;
      for (int y = 0; y < NAA; ++y) s += bx[y] * fb[y];
      gj[x] = s;
    }
  }

  // trailing cost of leaving A columns i..L1-1 (0-based) unaligned at the end
  std::vector<float> tailA(L1 + 1, 0.0f), tailB(L2 + 1, 0.0f);
  {
    float s = 0.0f;
    for (int i = L1 - 1; i >= 0; --i) {
      // cost of inserting columns i..L1-1 as one trailing gap run
      float run = (float)gapOpen * A.frac[i] + (float)gapExt * s;
      tailA[i] = run;
      s += A.frac[i];
    }
    s = 0.0f;
    for (int j = L2 - 1; j >= 0; --j) {
      float run = (float)gapOpen * B.frac[j] + (float)gapExt * s;
      tailB[j] = run;
      s += B.frac[j];
    }
  }

  const size_t W = (size_t)L2 + 1;
  std::vector<uint8_t> tb((size_t)(L1 + 1) * W, 0);

  std::vector<float> prevM(W, NEG), prevX(W, NEG), prevY(W, NEG);
  std::vector<float> curM(W, NEG), curX(W, NEG), curY(W, NEG);

  prevM[0] = 0.0f;
  // leading gap run of B (B columns consumed as gaps against A)
  {
    float s = 0.0f;
    for (int j = 1; j <= L2; ++j) {
      float run = (float)gapOpen * B.frac[j - 1] + (float)gapExt * s;
      prevY[j] = -run;
      s += B.frac[j - 1];
    }
  }

  float bestScore = NEG;
  int bestI = L1, bestJ = L2;

  const bool singleA = (A.n <= 1);
  const bool singleB = (B.n <= 1);
  // residue index per column for the single-row case
  std::vector<int> aRes(L1, 0), bRes(L2, 0);
  if (singleA) {
    // frequencies carry the identity of the single row
    for (int i = 0; i < L1; ++i) {
      const float *fa = &A.freq[(size_t)i * NAA];
      for (int x = 0; x < NAA; ++x)
        if (fa[x] > 0.5f) { aRes[i] = x; break; }
    }
  }
  if (singleB) {
    for (int j = 0; j < L2; ++j) {
      const float *fb = &B.freq[(size_t)j * NAA];
      for (int y = 0; y < NAA; ++y)
        if (fb[y] > 0.5f) { bRes[j] = y; break; }
    }
  }

  for (int i = 1; i <= L1; ++i) {
    const float *fa = &A.freq[(size_t)(i - 1) * NAA];
    const float openA = (float)(gapOpen * A.frac[i - 1]);
    const float extA = (float)(gapExt * A.frac[i - 1]);
    curM[0] = NEG;
    curY[0] = NEG;
    if (i == 1) curX[0] = -openA;
    else curX[0] = prevX[0] - extA;
    uint8_t *tbrow = &tb[(size_t)i * W];
    for (int j = 1; j <= L2; ++j) {
      float s;
      if (singleA) {
        s = G[(size_t)(j - 1) * NAA + aRes[i - 1]];
      } else {
        const float *gj = &G[(size_t)(j - 1) * NAA];
        float acc = 0.0f;
        for (int x = 0; x < NAA; ++x) acc += fa[x] * gj[x];
        s = acc;
      }
      (void)singleB;
      float bm = prevM[j - 1];
      int st = 0;
      if (prevX[j - 1] > bm) { bm = prevX[j - 1]; st = 1; }
      if (prevY[j - 1] > bm) { bm = prevY[j - 1]; st = 2; }
      uint8_t bits = (uint8_t)st;
      if (bm <= UNREACH) {
        curM[j] = NEG;
      } else {
        curM[j] = bm + s;
      }
      float xo = prevM[j] - openA;
      float xe = prevX[j] - extA;
      if (xo >= xe) { curX[j] = xo; bits |= 0u; }
      else { curX[j] = xe; bits |= 4u; }
      if (curX[j] <= UNREACH) curX[j] = NEG;
      float openB = (float)(gapOpen * B.frac[j - 1]);
      float extB = (float)(gapExt * B.frac[j - 1]);
      float yo = curM[j - 1] - openB;
      float ye = curY[j - 1] - extB;
      if (yo >= ye) { curY[j] = yo; bits |= 0u; }
      else { curY[j] = ye; bits |= 8u; }
      if (curY[j] <= UNREACH) curY[j] = NEG;
      tbrow[j] = bits;

      if (curM[j] > UNREACH) {
        float tv = curM[j] - tailA[i] - tailB[j];
        if (tv > bestScore) { bestScore = tv; bestI = i; bestJ = j; }
      }
    }
    prevM.swap(curM);
    prevX.swap(curX);
    prevY.swap(curY);
  }

  // traceback
  int i = bestI, j = bestJ;
  int state = 0;  // 0 match, 1 gap in B (A column inserted), 2 gap in A
  std::vector<uint8_t> ops;
  std::vector<int32_t> ais, bis;
  while (i > 0 || j > 0) {
    if (state == 0) {
      if (i == 0 || j == 0) break;
      ops.push_back(0);
      ais.push_back(i - 1);
      bis.push_back(j - 1);
      uint8_t bits = tb[(size_t)i * W + j];
      state = bits & 3u;
      --i;
      --j;
    } else if (state == 1) {
      if (j == 0) {  // leading run of A insertions
        for (int t = i - 1; t >= 0; --t) {
          ops.push_back(1);
          ais.push_back(t);
          bis.push_back(-1);
        }
        i = 0;
        break;
      }
      ops.push_back(1);
      ais.push_back(i - 1);
      bis.push_back(-1);
      uint8_t bits = tb[(size_t)i * W + j];
      state = (bits & 4u) ? 1 : 0;
      --i;
    } else {
      if (i == 0) {  // leading run of B insertions
        for (int t = j - 1; t >= 0; --t) {
          ops.push_back(2);
          ais.push_back(-1);
          bis.push_back(t);
        }
        j = 0;
        break;
      }
      ops.push_back(2);
      ais.push_back(-1);
      bis.push_back(j - 1);
      uint8_t bits = tb[(size_t)i * W + j];
      state = (bits & 8u) ? 2 : 0;
      --j;
    }
  }
  std::reverse(ops.begin(), ops.end());
  std::reverse(ais.begin(), ais.end());
  std::reverse(bis.begin(), bis.end());

  // trailing runs
  for (int t = bestI; t < L1; ++t) {
    ops.push_back(1);
    ais.push_back(t);
    bis.push_back(-1);
  }
  for (int t = bestJ; t < L2; ++t) {
    ops.push_back(2);
    ais.push_back(-1);
    bis.push_back(t);
  }

  path.op.swap(ops);
  path.ai.swap(ais);
  path.bi.swap(bis);
}

// Build merged rows from a path.
void applyPath(const Path &p, const std::vector<std::string> &rowsA,
               const std::vector<std::string> &rowsB,
               std::vector<std::string> &outA, std::vector<std::string> &outB) {
  size_t len = p.op.size();
  outA.assign(rowsA.size(), std::string());
  outB.assign(rowsB.size(), std::string());
  for (auto &s : outA) s.reserve(len);
  for (auto &s : outB) s.reserve(len);
  for (size_t k = 0; k < len; ++k) {
    if (p.op[k] == 0) {
      int ai = p.ai[k], bi = p.bi[k];
      for (size_t r = 0; r < rowsA.size(); ++r) outA[r].push_back(rowsA[r][ai]);
      for (size_t r = 0; r < rowsB.size(); ++r) outB[r].push_back(rowsB[r][bi]);
    } else if (p.op[k] == 1) {
      int ai = p.ai[k];
      for (size_t r = 0; r < rowsA.size(); ++r) outA[r].push_back(rowsA[r][ai]);
      for (size_t r = 0; r < rowsB.size(); ++r) outB[r].push_back('-');
    } else {
      int bi = p.bi[k];
      for (size_t r = 0; r < rowsA.size(); ++r) outA[r].push_back('-');
      for (size_t r = 0; r < rowsB.size(); ++r) outB[r].push_back(rowsB[r][bi]);
    }
  }
}

// ---------------------------------------------------------------- distances

// k-mer (k=4) multiset overlap distance.
int hashKmer(const unsigned char *r, int k) {
  uint64_t h = 1469598103934665603ULL;
  for (int i = 0; i < k; ++i) {
    h ^= (uint64_t)r[i];
    h *= 1099511628211ULL;
  }
  h ^= h >> 29;
  h *= 0xbf58476d1ce4e5b9ULL;
  h ^= h >> 32;
  return (int)(h & 0xffffffffULL);
}

std::vector<std::vector<uint32_t>> seqKmers(const std::vector<SeqRec> &seqs,
                                           int k) {
  std::vector<std::vector<uint32_t>> out(seqs.size());
  for (size_t s = 0; s < seqs.size(); ++s) {
    const std::string &str = seqs[s].seq;
    if ((int)str.size() < k) continue;
    std::vector<uint32_t> v;
    v.reserve(str.size());
    for (size_t i = 0; i + k <= str.size(); ++i) {
      unsigned char code[8];
      for (int t = 0; t < k; ++t) {
        int a = gAmino[(unsigned char)str[i + t]];
        if (a < 0) a = 20;
        code[t] = (unsigned char)a;
      }
      v.push_back((uint32_t)hashKmer(code, k));
    }
    std::sort(v.begin(), v.end());
    out[s] = std::move(v);
  }
  return out;
}

double multisetOverlap(const std::vector<uint32_t> &a,
                       const std::vector<uint32_t> &b) {
  size_t i = 0, j = 0;
  double common = 0.0;
  while (i < a.size() && j < b.size()) {
    if (a[i] == b[j]) {
      common += 1.0;
      ++i;
      ++j;
    } else if (a[i] < b[j]) {
      ++i;
    } else {
      ++j;
    }
  }
  return common;
}

// ---------------------------------------------------------------- guide tree

struct TreeNode {
  int left = -1, right = -1;
  int seq = -1;
  int depth = 0;
  int nseq = 0;
};

std::vector<TreeNode> buildUPGMA(std::vector<float> &D, int n, int dim) {
  std::vector<TreeNode> nodes;
  nodes.reserve(2 * n);
  for (int i = 0; i < n; ++i) {
    TreeNode t;
    t.seq = i;
    t.nseq = 1;
    nodes.push_back(t);
  }
  std::vector<char> active(nodes.size(), 1);
  std::vector<int> act;
  act.reserve(n);
  for (int i = 0; i < n; ++i) act.push_back(i);

  struct QE {
    float d;
    int a, b;
    bool operator<(const QE &o) const { return d > o.d; }
  };
  std::priority_queue<QE> pq;
  for (int i = 0; i < n; ++i)
    for (int j = i + 1; j < n; ++j)
      pq.push(QE{D[(size_t)i * dim + j], i, j});

  while ((int)act.size() > 1) {
    int a = -1, b = -1;
    float best = 0.0f;
    while (!pq.empty()) {
      QE e = pq.top();
      pq.pop();
      if (active[e.a] && active[e.b]) {
        a = e.a;
        b = e.b;
        best = e.d;
        break;
      }
    }
    if (a < 0) break;
    TreeNode t;
    t.left = a;
    t.right = b;
    t.nseq = nodes[a].nseq + nodes[b].nseq;
    t.depth = 1 + std::max(nodes[a].depth, nodes[b].depth);
    int c = (int)nodes.size();
    nodes.push_back(t);
    active.push_back(1);
    float na = (float)nodes[a].nseq, nb = (float)nodes[b].nseq;
    for (int k : act) {
      if (k == a || k == b) continue;
      float dk = (na * D[(size_t)a * dim + k] + nb * D[(size_t)b * dim + k]) / (na + nb);
      D[(size_t)c * dim + k] = dk;
      D[(size_t)k * dim + c] = dk;
    }
    for (int k : act) {
      if (k == a || k == b) continue;
      pq.push(QE{D[(size_t)c * dim + k], std::min(c, k), std::max(c, k)});
    }
    active[a] = active[b] = 0;
    act.erase(std::remove(act.begin(), act.end(), a), act.end());
    act.erase(std::remove(act.begin(), act.end(), b), act.end());
    act.push_back(c);
  }
  return nodes;
}

// ---------------------------------------------------------------- alignment

struct Group {
  std::vector<std::string> rows;
  int L = 0;
};

void mergeGroups(const Group &A, const Group &B, double go, double ge,
                 Group &out) {
  Profile pa, pb;
  buildProfile(A.rows, pa);
  buildProfile(B.rows, pb);
  Path p;
  alignProfiles(pa, pb, go, ge, p);
  std::vector<std::string> oa, ob;
  applyPath(p, A.rows, B.rows, oa, ob);
  out.rows.clear();
  out.rows.reserve(A.rows.size() + B.rows.size());
  for (auto &r : oa) out.rows.push_back(std::move(r));
  for (auto &r : ob) out.rows.push_back(std::move(r));
  out.L = out.rows.empty() ? 0 : (int)out.rows[0].size();
}

// Remove all-gap columns and renumber.
void trimEmptyColumns(std::vector<std::string> &rows) {
  if (rows.empty()) return;
  size_t L = rows[0].size();
  std::vector<char> keep(L, 0);
  for (const std::string &r : rows)
    for (size_t c = 0; c < L; ++c)
      if (r[c] != '-') keep[c] = 1;
  size_t total = 0;
  for (size_t c = 0; c < L; ++c) total += keep[c];
  if (total == L) return;
  for (std::string &r : rows) {
    std::string nr;
    nr.reserve(total);
    for (size_t c = 0; c < L; ++c)
      if (keep[c]) nr.push_back(r[c]);
    r.swap(nr);
  }
}

}  // namespace

// ---------------------------------------------------------------- main

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s <in.fasta> <out.afa> [threads]\n", argv[0]);
    return 2;
  }
  const char *inPath = argv[1];
  const char *outPath = argv[2];
  int nthreads = argc > 3 ? atoi(argv[3]) : 1;
  if (nthreads < 1) nthreads = 1;

  double gapOpen = 6.0, gapExt = 0.5;
  int refinePasses = 3;
  if (const char *e = getenv("CADENZA_GO")) gapOpen = atof(e);
  if (const char *e = getenv("CADENZA_GE")) gapExt = atof(e);
  if (const char *e = getenv("CADENZA_REFINE")) refinePasses = atoi(e);
  int kmer = 4;
  if (const char *e = getenv("CADENZA_K")) kmer = atoi(e);

  for (int i = 0; i < 256; ++i) gAmino[i] = -1;
  for (int i = 0; i < NAA; ++i) {
    gAmino[(unsigned char)AACHARS[i]] = i;
    for (int j = 0; j < NAA; ++j) gBL[i][j] = (float)BL62[i][j];
  }
  gAmino[(unsigned char)'X'] = 20;
  gAmino[(unsigned char)'B'] = 20;
  gAmino[(unsigned char)'Z'] = 20;
  gAmino[(unsigned char)'U'] = 20;
  gAmino[(unsigned char)'O'] = 20;

  std::vector<SeqRec> seqs;
  if (!readFasta(inPath, seqs)) {
    fprintf(stderr, "cadenza: cannot read %s\n", inPath);
    return 1;
  }
  int n = (int)seqs.size();
  if (n == 0) {
    fprintf(stderr, "cadenza: no sequences\n");
    return 1;
  }
  if (n == 1) {
    std::vector<std::string> rows(1, seqs[0].seq);
    writeAlignment(outPath, seqs, rows);
    return 0;
  }

  // ---- distances
  std::vector<std::vector<uint32_t>> kmers = seqKmers(seqs, kmer);
  std::vector<float> D((size_t)(2 * n) * (2 * n), 0.0f);
  parallelFor(nthreads, n, [&](int i) {
    for (int j = i + 1; j < n; ++j) {
      double common = multisetOverlap(kmers[i], kmers[j]);
      double ni = (double)kmers[i].size(), nj = (double)kmers[j].size();
      double denom = std::sqrt(ni * nj);
      double sim = denom > 0 ? common / denom : 0.0;
      if (sim > 1.0) sim = 1.0;
      float d = (float)(1.0 - sim);
      D[(size_t)i * (2 * n) + j] = d;
      D[(size_t)j * (2 * n) + i] = d;
    }
  });

  // ---- guide tree
  std::vector<TreeNode> nodes = buildUPGMA(D, n, 2 * n);
  int root = (int)nodes.size() - 1;

  // ---- progressive alignment, level by level (parallel within a level)
  std::vector<Group> groups(nodes.size());
  for (int i = 0; i < n; ++i) {
    groups[i].rows.push_back(seqs[i].seq);
    groups[i].L = (int)seqs[i].seq.size();
  }
  int maxDepth = 0;
  for (const auto &t : nodes) maxDepth = std::max(maxDepth, t.depth);
  for (int d = maxDepth; d >= 1; --d) {
    std::vector<int> level;
    for (int i = (int)nodes.size() - 1; i >= 0; --i)
      if (nodes[i].depth == d) level.push_back(i);
    std::vector<Group> results(level.size());
    parallelFor(nthreads, (int)level.size(), [&](int t) {
      const TreeNode &node = nodes[level[t]];
      mergeGroups(groups[node.left], groups[node.right], gapOpen, gapExt,
                  results[t]);
    });
    for (size_t t = 0; t < level.size(); ++t) {
      groups[level[t]] = std::move(results[t]);
      const TreeNode &node = nodes[level[t]];
      groups[node.left].rows.clear();
      groups[node.right].rows.clear();
    }
  }

  std::vector<std::string> rows = groups[root].rows;
  trimEmptyColumns(rows);

  // ---- iterative refinement
  if (refinePasses > 0 && n > 2) {
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::mt19937 rng(12345u);
    for (int pass = 0; pass < refinePasses; ++pass) {
      std::shuffle(order.begin(), order.end(), rng);
      for (int q : order) {
        Group A;
        A.rows.push_back(rows[q]);
        A.L = (int)A.rows[0].size();
        Group B;
        B.rows.reserve(n - 1);
        for (int r = 0; r < n; ++r)
          if (r != q) B.rows.push_back(rows[r]);
        B.L = B.rows.empty() ? 0 : (int)B.rows[0].size();
        Group C;
        mergeGroups(A, B, gapOpen, gapExt, C);
        // C.rows[0] is the query, C.rows[1..] the others in their original
        // relative order.
        rows[q] = C.rows[0];
        int k = 1;
        for (int r = 0; r < n; ++r)
          if (r != q) rows[r] = C.rows[k++];
      }
      trimEmptyColumns(rows);
    }
  }

  // rows are indexed by input sequence index
  writeAlignment(outPath, seqs, rows);
  return 0;
}
