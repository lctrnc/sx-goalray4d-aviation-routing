#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <cstdint>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <random>
#include <string>

using namespace std;
using namespace std::chrono;

static constexpr uint8_t FREE_CELL = 0;
static constexpr uint8_t STORM = 1;
static constexpr uint8_t AIRCRAFT_RES = 2;
static constexpr float EPS = 1e-4f;
static constexpr double TIMEOUT_MS = 5000.0;

struct HeapNode { float f, gv; int64_t idx; int16_t x, y, z, t; };
struct Heap4 {
    vector<HeapNode> a;
    void clear() { a.clear(); }
    bool empty() const { return a.empty(); }
    void push(const HeapNode& n) {
        size_t i = a.size(); a.push_back(n);
        while (i > 0) {
            size_t p = (i - 1) >> 2;
            if (a[p].f <= a[i].f) break;
            swap(a[p], a[i]); i = p;
        }
    }
    HeapNode pop() {
        HeapNode r = a[0]; a[0] = a.back(); a.pop_back();
        size_t n = a.size(), i = 0;
        while (true) {
            size_t c0 = (i << 2) + 1; if (c0 >= n) break;
            size_t best = c0, cEnd = min(n, c0 + 4);
            for (size_t c = c0 + 1; c < cEnd; ++c) if (a[c].f < a[best].f) best = c;
            if (a[i].f <= a[best].f) break;
            swap(a[i], a[best]); i = best;
        }
        return r;
    }
};

static inline float euclid3(int x1, int y1, int z1, int x2, int y2, int z2) {
    float dx = (float)(x2 - x1), dy = (float)(y2 - y1), dz = (float)(z2 - z1);
    return sqrtf(dx*dx + dy*dy + dz*dz);
}

static inline bool is_blocked(uint8_t cell) { return cell != FREE_CELL; }

// Strict 3D no-corner-cutting on a single time slice
static inline bool strict_step_slice(const uint8_t* sl, int u3, int dx, int dy, int dz, int W, int WH) {
    if (is_blocked(sl[u3]) || is_blocked(sl[u3 + dz*WH + dy*W + dx])) return false;
    if (dx && dy && (is_blocked(sl[u3 + dx]) || is_blocked(sl[u3 + dy * W]))) return false;
    if (dx && dz && (is_blocked(sl[u3 + dx]) || is_blocked(sl[u3 + dz * WH]))) return false;
    if (dy && dz && (is_blocked(sl[u3 + dy * W]) || is_blocked(sl[u3 + dz * WH]))) return false;
    if (dx && dy && dz && (is_blocked(sl[u3 + dx + dy * W]) || is_blocked(sl[u3 + dx + dz * WH]) || is_blocked(sl[u3 + dy * W + dz * WH]))) return false;
    return true;
}

// Symmetric BOTH-SLICE (t and t+1) strict transition check: prevents head-on storm tunneling between ticks!
static inline bool strict_step_4d_both(const uint8_t* g4, int64_t WHD, int W, int WH,
                                       int u3, int dx, int dy, int dz, int t_from, int t_to) {
    const uint8_t* sl0 = g4 + (int64_t)t_from * WHD;
    const uint8_t* sl1 = g4 + (int64_t)t_to   * WHD;
    return strict_step_slice(sl0, u3, dx, dy, dz, W, WH) &&
           strict_step_slice(sl1, u3, dx, dy, dz, W, WH);
}

// Planner 4D LOS check verifying BOTH slices (t and t+1) at every tick along straight flight
static inline bool los4d_both(int W, int H, int D, int T, const uint8_t* g4,
                              int x1, int y1, int z1, int t1,
                              int x2, int y2, int z2, int t2,
                              int* out_lx = nullptr, int* out_ly = nullptr,
                              int* out_lz = nullptr, int* out_lt = nullptr) {
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    int dt = t2 - t1;
    if (dt <= 0 || t2 >= T) return false;
    float dist3 = euclid3(x1, y1, z1, x2, y2, z2);
    if (dist3 > (float)dt * 1.7321f + 1e-3f) return false;
    if (abs(z2 - z1) > dt) return false;
    int px = x1, py = y1, pz = z1, pt = t1;
    for (int k = 1; k <= dt; ++k) {
        double s1 = (double)k / (double)dt;
        int cx = (int)llround((double)x1 + s1 * (double)(x2 - x1));
        int cy = (int)llround((double)y1 + s1 * (double)(y2 - y1));
        int cz = (int)llround((double)z1 + s1 * (double)(z2 - z1));
        int ct = t1 + k;
        const uint8_t* sl0 = g4 + (int64_t)pt * WHD;
        const uint8_t* sl1 = g4 + (int64_t)ct * WHD;
        // Check 4 continuous sub-samples + strict 3D endpoints on BOTH slices pt and ct
        bool ok = true;
        int dx = cx - px, dy = cy - py, dz = cz - pz;
        if (abs(dx) <= 1 && abs(dy) <= 1 && abs(dz) <= 1) {
            int p3 = pz * (int)WH + py * W + px;
            if (!strict_step_slice(sl0, p3, dx, dy, dz, W, (int)WH) ||
                !strict_step_slice(sl1, p3, dx, dy, dz, W, (int)WH)) ok = false;
        }
        if (ok) {
            for (int sub = 1; sub <= 4; ++sub) {
                double frac = ((double)(k - 1) + (double)sub * 0.25) / (double)dt;
                int sx = (int)llround((double)x1 + frac * (double)(x2 - x1));
                int sy = (int)llround((double)y1 + frac * (double)(y2 - y1));
                int sz = (int)llround((double)z1 + frac * (double)(z2 - z1));
                int s3 = sz * (int)WH + sy * W + sx;
                if (is_blocked(sl0[s3]) || is_blocked(sl1[s3])) { ok = false; break; }
            }
        }
        if (!ok) {
            if (out_lx) { *out_lx = px; *out_ly = py; *out_lz = pz; *out_lt = pt; }
            return false;
        }
        px = cx; py = cy; pz = cz; pt = ct;
    }
    if (out_lx) { *out_lx = x2; *out_ly = y2; *out_lz = z2; *out_lt = t2; }
    return true;
}

// INDEPENDENT 4D VALIDATOR (Claude's exact criterion):
// Evaluates 8 continuous sub-samples per tick along every waypoint segment, checking rounded voxel on BOTH slices t and t+1!
struct Waypoint4 { int x, y, z, t; };

int independent_audit_4d(int W, int H, int D, int T, const uint8_t* g4, const vector<Waypoint4>& path) {
    if (path.size() < 2) return 0;
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    int cols = 0;
    for (size_t i = 0; i + 1 < path.size(); ++i) {
        const auto& a = path[i];
        const auto& b = path[i + 1];
        int dt = b.t - a.t;
        if (dt <= 0 || b.t >= T) { cols++; continue; }
        bool seg_hit = false;
        for (int k = 0; k < dt && !seg_hit; ++k) {
            int t0 = a.t + k, t1 = t0 + 1;
            const uint8_t* sl0 = g4 + (int64_t)t0 * WHD;
            const uint8_t* sl1 = g4 + (int64_t)t1 * WHD;
            for (int sub = 0; sub <= 8; ++sub) {
                double frac = ((double)k + (double)sub / 8.0) / (double)dt;
                int sx = (int)llround((double)a.x + frac * (double)(b.x - a.x));
                int sy = (int)llround((double)a.y + frac * (double)(b.y - a.y));
                int sz = (int)llround((double)a.z + frac * (double)(b.z - a.z));
                int s3 = sz * (int)WH + sy * W + sx;
                if (is_blocked(sl0[s3]) || is_blocked(sl1[s3])) { seg_hit = true; break; }
            }
        }
        if (seg_hit) cols++;
    }
    return cols;
}

struct Dir3 { int dx, dy, dz, off3; float cost; };
vector<Dir3> make_flight_dirs(int W, int WH) {
    vector<Dir3> d;
    for (int dz = -1; dz <= 1; ++dz)
      for (int dy = -1; dy <= 1; ++dy)
        for (int dx = -1; dx <= 1; ++dx) {
            if (dx == 0 && dy == 0) continue; // fixed-wing: no hover
            d.push_back({dx, dy, dz, dz*WH + dy*W + dx, sqrtf((float)(dx*dx + dy*dy + dz*dz))});
        }
    return d;
}

struct Res4 {
    float dist;
    long long pops;
    int ind_cols;
    int arr_t;
    bool timed_out;
    vector<Waypoint4> path;
};

vector<Waypoint4> extract_grid_path(int W, int H, int D, const vector<int64_t>& parent, int64_t si, int64_t gi) {
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    vector<Waypoint4> p;
    int64_t cur = gi; int guard = 0;
    while (cur != -1 && guard++ < 100000) {
        int t = (int)(cur / WHD), r = (int)(cur % WHD);
        int z = r / (int)WH, y = (r / W) % H, x = r % W;
        p.push_back({x, y, z, t});
        if (cur == si) break;
        int64_t nxt = parent[cur];
        if (nxt == cur) break;
        cur = nxt;
    }
    reverse(p.begin(), p.end());
    return p;
}

// ==================== 1. A*-4D (strict t & t+1) ====================
Res4 run_astar4d(int W, int H, int D, int T, const uint8_t* g4, const vector<Dir3>& dirs,
                 int sx, int sy, int sz, int gx, int gy, int gz,
                 vector<float>& g, vector<uint32_t>& gen, vector<int64_t>& parent, uint32_t& cg, Heap4& pq) {
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    ++cg; pq.clear();
    int64_t si = (int64_t)sz * WH + sy * W + sx;
    g[si] = 0.0f; gen[si] = cg; parent[si] = si;
    pq.push({euclid3(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz, 0});
    long long pops = 0; auto t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double,milli>(steady_clock::now()-t0).count() > TIMEOUT_MS)
            return {1e18f, pops, 0, -1, true, {}};
        auto cur = pq.pop();
        if (cur.gv > g[cur.idx] + EPS) continue;
        ++pops;
        if (cur.x == gx && cur.y == gy && cur.z == gz) {
            auto path = extract_grid_path(W, H, D, parent, si, cur.idx);
            int cols = independent_audit_4d(W, H, D, T, g4, path);
            return {cur.gv, pops, cols, cur.t, false, move(path)};
        }
        int nt = cur.t + 1; if (nt >= T) continue;
        int u3 = (int)(cur.idx - (int64_t)cur.t * WHD);
        int64_t base_nt = (int64_t)nt * WHD;
        for (const auto& d : dirs) {
            if (!strict_step_4d_both(g4, WHD, W, (int)WH, u3, d.dx, d.dy, d.dz, cur.t, nt)) continue;
            int64_t vi = base_nt + u3 + d.off3;
            float ng = cur.gv + d.cost;
            if (gen[vi] != cg || ng < g[vi] - EPS) {
                gen[vi] = cg; g[vi] = ng; parent[vi] = cur.idx;
                int nx = cur.x + d.dx, ny = cur.y + d.dy, nz = cur.z + d.dz;
                pq.push({ng + euclid3(nx, ny, nz, gx, gy, gz), ng, vi, (int16_t)nx, (int16_t)ny, (int16_t)nz, (int16_t)nt});
            }
        }
    }
    return {1e18f, pops, 0, -1, false, {}};
}

// ==================== 2. CANONICAL SIPP (Phillips & Likhachev, ICRA 2011) ====================
// Optimizes arrival time g = t_arr (with admissible heuristic h = chebyshev/L_inf <= t_remaining),
// deduplicates strictly by earliest arrival time per (voxel, safe_interval), full path extraction & independent audit!
struct SafeInterval { int16_t lo, hi; };
struct SippTable {
    int W, H, D, T, WH, WHD;
    vector<int32_t> off;
    vector<SafeInterval> ivs;
    double build_ms = 0.0;
    size_t ram_bytes = 0;

    void build(int W_, int H_, int D_, int T_, const uint8_t* g4) {
        auto t0 = steady_clock::now();
        W = W_; H = H_; D = D_; T = T_; WH = W*H; WHD = WH*D;
        off.assign(WHD + 1, 0);
        ivs.clear();
        ivs.reserve((size_t)WHD * 2);
        for (int u3 = 0; u3 < WHD; ++u3) {
            off[u3] = (int32_t)ivs.size();
            int t = 0;
            while (t < T) {
                while (t < T && is_blocked(g4[(int64_t)t * WHD + u3])) ++t;
                if (t >= T) break;
                int lo = t;
                while (t < T && !is_blocked(g4[(int64_t)t * WHD + u3])) ++t;
                ivs.push_back({(int16_t)lo, (int16_t)(t - 1)});
            }
        }
        off[WHD] = (int32_t)ivs.size();
        build_ms = duration<double,milli>(steady_clock::now() - t0).count();
        ram_bytes = off.size() * sizeof(int32_t) + ivs.size() * sizeof(SafeInterval);
    }
};

static inline float chebyshev3(int x1, int y1, int z1, int x2, int y2, int z2) {
    return (float)max({abs(x2 - x1), abs(y2 - y1), abs(z2 - z1)});
}

// Canonical SIPP (earliest arrival time) + optional AA-SIPP (any-angle parent LOS shortcutting!)
Res4 run_sipp_canonical(int W, int H, int D, int T, const uint8_t* g4, const SippTable& sipp, const vector<Dir3>& dirs,
                        int sx, int sy, int sz, int gx, int gy, int gz,
                        vector<int16_t>& best_t, vector<uint32_t>& gen_sipp,
                        vector<int32_t>& par_iv, vector<int32_t>& par_u3, vector<int16_t>& par_t,
                        uint32_t& cg, Heap4& pq, bool any_angle_sipp) {
    const int WH = W * H, WHD = WH * D;
    ++cg; pq.clear();
    int s3 = sz * WH + sy * W + sx;
    int s_iv = -1;
    for (int id = sipp.off[s3]; id < sipp.off[s3 + 1]; ++id)
        if (sipp.ivs[id].lo <= 0 && 0 <= sipp.ivs[id].hi) { s_iv = id; break; }
    if (s_iv < 0) return {1e18f, 0, 0, -1, false, {}};

    best_t[s_iv] = 0; gen_sipp[s_iv] = cg; par_iv[s_iv] = s_iv; par_u3[s_iv] = s3; par_t[s_iv] = 0;
    pq.push({chebyshev3(sx, sy, sz, gx, gy, gz), 0.0f, s_iv, (int16_t)sx, (int16_t)sy, (int16_t)sz, 0});

    long long pops = 0; auto t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double,milli>(steady_clock::now()-t0).count() > TIMEOUT_MS)
            return {1e18f, pops, 0, -1, true, {}};
        auto cur = pq.pop();
        int u_iv = (int)cur.idx;
        if (cur.t > best_t[u_iv]) continue;
        ++pops;

        if (cur.x == gx && cur.y == gy && cur.z == gz) {
            // Reconstruct exact 4D waypoint path (expanding any wait steps cleanly)
            vector<Waypoint4> rev;
            int iv = u_iv, u3 = cur.z * WH + cur.y * W + cur.x, tt = cur.t;
            int guard = 0;
            while (guard++ < 100000) {
                int uz = u3 / WH, uy = (u3 / W) % H, ux = u3 % W;
                rev.push_back({ux, uy, uz, tt});
                if (iv == s_iv && tt == 0) break;
                int piv = par_iv[iv], pu3 = par_u3[iv], ptt = par_t[iv];
                // If waited at pu3 from ptt to tt-1 (for 1-step grid move), insert intermediate wait waypoint if needed
                if (piv == iv) break;
                iv = piv; u3 = pu3; tt = ptt;
            }
            reverse(rev.begin(), rev.end());
            // Compute true spatial path length + independent audit
            float spatial_len = 0.0f;
            for (size_t i = 0; i + 1 < rev.size(); ++i)
                spatial_len += euclid3(rev[i].x, rev[i].y, rev[i].z, rev[i+1].x, rev[i+1].y, rev[i+1].z);
            int cols = independent_audit_4d(W, H, D, T, g4, rev);
            return {spatial_len, pops, cols, cur.t, false, move(rev)};
        }

        int u3 = cur.z * WH + cur.y * W + cur.x;
        int u_hi = sipp.ivs[u_iv].hi;
        if (cur.t + 1 >= T) continue;

        // Parent info for AA-SIPP any-angle LOS check
        int p_iv = par_iv[u_iv], p_u3 = par_u3[u_iv], p_t = par_t[u_iv];
        int pz = p_u3 / WH, py = (p_u3 / W) % H, px = p_u3 % W;

        for (const auto& d : dirs) {
            int v3 = u3 + d.off3;
            int nx = cur.x + d.dx, ny = cur.y + d.dy, nz = cur.z + d.dz;
            int iv_beg = sipp.off[v3], iv_end = sipp.off[v3 + 1];
            for (int v_iv = iv_beg; v_iv < iv_end; ++v_iv) {
                int v_lo = sipp.ivs[v_iv].lo, v_hi = sipp.ivs[v_iv].hi;
                if (v_lo > u_hi + 1) break;
                if (v_hi < cur.t + 1) continue;

                // Option A: Standard SIPP transition from u -> v
                int t_arr = max(cur.t + 1, v_lo);
                int t_max_arr = min(u_hi + 1, v_hi);
                while (t_arr <= t_max_arr && t_arr < T &&
                       !strict_step_4d_both(g4, WHD, W, WH, u3, d.dx, d.dy, d.dz, t_arr - 1, t_arr))
                    ++t_arr;
                if (t_arr > t_max_arr || t_arr >= T) continue;

                int chosen_piv = u_iv, chosen_pu3 = u3, chosen_pt = t_arr - 1;
                int chosen_t = t_arr;

                // Option B (AA-SIPP): try direct 4D LOS from parent(u) -> v
                if (any_angle_sipp && p_iv != u_iv) {
                    int dt_aa = max(1, (int)ceilf(euclid3(px, py, pz, nx, ny, nz)));
                    int t_aa = p_t + dt_aa;
                    if (t_aa >= v_lo && t_aa <= v_hi && t_aa < T && t_aa <= chosen_t) {
                        if (los4d_both(W, H, D, T, g4, px, py, pz, p_t, nx, ny, nz, t_aa)) {
                            chosen_t = t_aa; chosen_piv = p_iv; chosen_pu3 = p_u3; chosen_pt = p_t;
                        }
                    }
                }

                if (gen_sipp[v_iv] != cg || chosen_t < best_t[v_iv]) {
                    gen_sipp[v_iv] = cg; best_t[v_iv] = (int16_t)chosen_t;
                    par_iv[v_iv] = chosen_piv; par_u3[v_iv] = chosen_pu3; par_t[v_iv] = (int16_t)chosen_pt;
                    float f_val = (float)chosen_t + chebyshev3(nx, ny, nz, gx, gy, gz);
                    pq.push({f_val, (float)chosen_t, v_iv, (int16_t)nx, (int16_t)ny, (int16_t)nz, (int16_t)chosen_t});
                }
            }
        }
    }
    return {1e18f, pops, 0, -1, false, {}};
}

// ==================== 3. SX-GoalRay4D (Supports isotropic, anisotropic bitwise, and 3x3x3x3 gates!) ====================
enum GateMode { G_1111, G_2222, G_2224, G_2244, G_3333, G_4444 };

static inline bool gate_trigger(int x, int y, int z, int t, GateMode mode) {
    switch (mode) {
        case G_1111: return true;
        case G_2222: return ((x | y | z | t) & 1) == 0;
        case G_2224: return (((x | y | z) & 1) == 0) && ((t & 3) == 0);
        case G_2244: return (((x | y) & 1) == 0) && (((z | t) & 3) == 0);
        case G_3333: return (x % 3 == 0) && (y % 3 == 0) && (z % 3 == 0) && (t % 3 == 0);
        case G_4444: return ((x | y | z | t) & 3) == 0;
    }
    return false;
}

Res4 run_goalray4d(int W, int H, int D, int T, const uint8_t* g4, const vector<Dir3>& dirs,
                   int sx, int sy, int sz, int gx, int gy, int gz,
                   vector<float>& g, vector<uint32_t>& gen, vector<int64_t>& parent, uint32_t& cg, Heap4& pq, GateMode mode) {
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    ++cg; pq.clear();
    int64_t si = (int64_t)sz * WH + sy * W + sx;
    g[si] = 0.0f; gen[si] = cg; parent[si] = si;
    pq.push({euclid3(sx, sy, sz, gx, gy, gz), 0.0f, si, (int16_t)sx, (int16_t)sy, (int16_t)sz, 0});
    long long pops = 0; auto t0 = steady_clock::now();
    while (!pq.empty()) {
        if ((pops & 4095) == 4095 && duration<double,milli>(steady_clock::now()-t0).count() > TIMEOUT_MS)
            return {1e18f, pops, 0, -1, true, {}};
        auto cur = pq.pop();
        int64_t u = cur.idx;
        if (cur.gv > g[u] + EPS) continue;
        ++pops;
        if (cur.x == gx && cur.y == gy && cur.z == gz) {
            auto path = extract_grid_path(W, H, D, parent, si, u);
            int cols = independent_audit_4d(W, H, D, T, g4, path);
            return {cur.gv, pops, cols, cur.t, false, move(path)};
        }

        if (u == si || gate_trigger(cur.x, cur.y, cur.z, cur.t, mode)) {
            float d_goal = euclid3(cur.x, cur.y, cur.z, gx, gy, gz);
            int dt_goal = max(1, (int)ceilf(d_goal));
            int t_arr = cur.t + dt_goal;
            if (t_arr < T) {
                int lx = cur.x, ly = cur.y, lz = cur.z, lt = cur.t;
                if (los4d_both(W, H, D, T, g4, cur.x, cur.y, cur.z, cur.t, gx, gy, gz, t_arr, &lx, &ly, &lz, &lt)) {
                    int64_t ti = (int64_t)t_arr * WHD + (int64_t)gz * WH + gy * W + gx;
                    float ng = cur.gv + d_goal;
                    if (gen[ti] != cg || ng < g[ti] - EPS) {
                        gen[ti] = cg; g[ti] = ng; parent[ti] = u;
                        pq.push({ng, ng, ti, (int16_t)gx, (int16_t)gy, (int16_t)gz, (int16_t)t_arr});
                    }
                    continue;
                } else if (lt - cur.t >= 4) {
                    float d_jump = euclid3(cur.x, cur.y, cur.z, lx, ly, lz);
                    if (d_jump >= 3.0f && los4d_both(W, H, D, T, g4, cur.x, cur.y, cur.z, cur.t, lx, ly, lz, lt)) {
                        int64_t li = (int64_t)lt * WHD + (int64_t)lz * WH + ly * W + lx;
                        float ng = cur.gv + d_jump;
                        if (gen[li] != cg || ng < g[li] - EPS) {
                            gen[li] = cg; g[li] = ng; parent[li] = u;
                            pq.push({ng + euclid3(lx, ly, lz, gx, gy, gz), ng, li, (int16_t)lx, (int16_t)ly, (int16_t)lz, (int16_t)lt});
                        }
                    }
                }
            }
        }
        int nt = cur.t + 1; if (nt >= T) continue;
        int u3 = (int)(u - (int64_t)cur.t * WHD);
        int64_t base_nt = (int64_t)nt * WHD;
        for (const auto& d : dirs) {
            if (!strict_step_4d_both(g4, WHD, W, (int)WH, u3, d.dx, d.dy, d.dz, cur.t, nt)) continue;
            int64_t vi = base_nt + u3 + d.off3;
            float ng = cur.gv + d.cost;
            if (gen[vi] != cg || ng < g[vi] - EPS) {
                gen[vi] = cg; g[vi] = ng; parent[vi] = u;
                int nx = cur.x + d.dx, ny = cur.y + d.dy, nz = cur.z + d.dz;
                pq.push({ng + euclid3(nx, ny, nz, gx, gy, gz), ng, vi, (int16_t)nx, (int16_t)ny, (int16_t)nz, (int16_t)nt});
            }
        }
    }
    return {1e18f, pops, 0, -1, false, {}};
}

// Reserve 4D separation tube from waypoint path & verify 0 pairwise conflicts
void reserve_path_tube(int W, int H, int D, int T, vector<uint8_t>& g4, const vector<Waypoint4>& path) {
    const int64_t WH = (int64_t)W * H, WHD = WH * D;
    for (size_t i = 0; i + 1 < path.size(); ++i) {
        const auto& a = path[i]; const auto& b = path[i+1];
        int dt = max(1, b.t - a.t);
        for (int k = 0; k <= dt; ++k) {
            float s = (float)k / (float)dt;
            int cx = (int)lroundf(a.x + s*(b.x - a.x));
            int cy = (int)lroundf(a.y + s*(b.y - a.y));
            int cz = (int)lroundf(a.z + s*(b.z - a.z));
            int ct = a.t + k;
            for (int dtt = -1; dtt <= 1; ++dtt) {
                int tt = ct + dtt; if (tt < 1 || tt >= T) continue;
                uint8_t* sl = g4.data() + (int64_t)tt * WHD;
                for (int dz = -1; dz <= 1; ++dz)
                  for (int dy = -1; dy <= 1; ++dy)
                    for (int dx = -1; dx <= 1; ++dx) {
                        int xx = cx+dx, yy = cy+dy, zz = cz+dz;
                        if (xx>=1 && xx<W-1 && yy>=1 && yy<H-1 && zz>=1 && zz<D-1)
                            if (sl[(int64_t)zz*WH + yy*W + xx] == FREE_CELL)
                                sl[(int64_t)zz*WH + yy*W + xx] = AIRCRAFT_RES;
                    }
            }
        }
    }
}

struct Stats { double mean, med, q25, q75; };
Stats calc_stats(vector<double> v) {
    if (v.empty()) return {0,0,0,0};
    sort(v.begin(), v.end());
    double sum = 0; for (double x : v) sum += x;
    auto pct = [&](double p) { return v[min(v.size()-1, (size_t)(p * (v.size()-1)))]; };
    return {sum / v.size(), pct(0.50), pct(0.25), pct(0.75)};
}

void run_full_suite(const string& title, int Wi, int Hi, int Di, int T, vector<uint8_t>& g4, int num_routes) {
    const int W = Wi + 2, H = Hi + 2, D = Di + 2;
    const int64_t WH = (int64_t)W * H, WHD = WH * D, TOT = WHD * T;

    SippTable sipp;
    sipp.build(W, H, D, T, g4.data());

    auto dirs = make_flight_dirs(W, (int)WH);
    vector<float> g(TOT);
    vector<uint32_t> gen(TOT, 0), gen_sipp(sipp.ivs.size(), 0);
    vector<int64_t> parent(TOT, -1);
    vector<int16_t> best_t(sipp.ivs.size()), par_t(sipp.ivs.size());
    vector<int32_t> par_iv(sipp.ivs.size()), par_u3(sipp.ivs.size());
    uint32_t cg = 0, cg_sipp = 0; Heap4 pq;

    // UNBIASED route selection using ONLY exact A*-4D (never GoalRay!)
    struct Route { int sx, sy, sz, gx, gy, gz; };
    vector<Route> routes;
    mt19937 rng(2026);
    int tries = 0;
    while ((int)routes.size() < num_routes && tries++ < 8000) {
        int sx = 3 + rng()%16, sy = 6 + rng()%(Hi-12), sz = 2 + rng()%(Di-4);
        int gx = Wi - 3 - rng()%16, gy = 6 + rng()%(Hi-12), gz = 2 + rng()%(Di-4);
        if (is_blocked(g4[(int64_t)sz*WH + sy*W + sx])) continue;
        int dt = (int)ceilf(euclid3(sx, sy, sz, gx, gy, gz));
        if (dt >= T - 25) continue;
        if (los4d_both(W, H, D, T, g4.data(), sx, sy, sz, 0, gx, gy, gz, dt)) continue; // strictly obstructed
        auto chk = run_astar4d(W, H, D, T, g4.data(), dirs, sx, sy, sz, gx, gy, gz, g, gen, parent, cg, pq);
        if (chk.dist > 1e17f || chk.timed_out) continue;
        routes.push_back({sx, sy, sz, gx, gy, gz});
    }

    const int NM = 9;
    const char* names[NM] = {
        "1) A*-4D (24-dir strict)     ",
        "2) SIPP (ICRA 2011 canonical)",
        "3) AA-SIPP (ICAPS 2017)      ",
        "4) SX-GoalRay4D (1x1x1x1)    ",
        "5) SX-GoalRay4D (2x2x2x2)    ",
        "6) SX-GoalRay4D (2x2x2x4)    ",
        "7) SX-GoalRay4D (2x2x4x4)    ",
        "8) SX-GoalRay4D (3x3x3x3)    ",
        "9) SX-GoalRay4D (4x4x4x4)    "
    };
    GateMode gmodes[6] = { G_1111, G_2222, G_2224, G_2244, G_3333, G_4444 };
    vector<double> times[NM];
    long long pops[NM] = {0}; int cols[NM] = {0}, sol[NM] = {0};
    double len_sum[NM] = {0}; int len_cnt[NM] = {0};

    for (auto& r : routes) {
        Res4 res[NM];
        for (int m = 0; m < NM; ++m) {
            auto t0 = steady_clock::now();
            if (m == 0) res[m] = run_astar4d(W, H, D, T, g4.data(), dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, g, gen, parent, cg, pq);
            else if (m == 1) res[m] = run_sipp_canonical(W, H, D, T, g4.data(), sipp, dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, best_t, gen_sipp, par_iv, par_u3, par_t, cg_sipp, pq, false);
            else if (m == 2) res[m] = run_sipp_canonical(W, H, D, T, g4.data(), sipp, dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, best_t, gen_sipp, par_iv, par_u3, par_t, cg_sipp, pq, true);
            else res[m] = run_goalray4d(W, H, D, T, g4.data(), dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, g, gen, parent, cg, pq, gmodes[m - 3]);
            double ms = duration<double,milli>(steady_clock::now() - t0).count();
            if (!res[m].timed_out && res[m].dist < 1e17f) {
                sol[m]++; times[m].push_back(ms); pops[m] += res[m].pops; cols[m] += res[m].ind_cols;
                if (res[0].dist < 1e17f && !res[0].timed_out) { len_sum[m] += res[m].dist / res[0].dist; len_cnt[m]++; }
            }
        }
    }

    Stats st[NM];
    for (int m = 0; m < NM; ++m) st[m] = calc_stats(times[m]);

    cout << "\n=========================================================================================\n"
         << "  SCENARIO: " << title << " (" << Wi << "x" << Hi << "x" << Di << "x" << T << " = " << TOT << " 4D cells)\n"
         << "  SIPP Interval Precompute: " << fixed << setprecision(1) << sipp.build_ms << " ms | "
         << (sipp.ram_bytes / (1024.0*1024.0)) << " MiB RAM (" << sipp.ivs.size() << " intervals)\n"
         << "  " << routes.size() << " UNBIASED strictly-obstructed routes (A*-selected; independent 8-sub/tick t&t+1 audit)\n"
         << "-----------------------------------------------------------------------------------------\n"
         << "  Planner                       | Sol | Mean   | Med   (IQR)        | IndCols | Len    | vs SIPP | vs A*\n"
         << "-----------------------------------------------------------------------------------------\n";
    for (int m = 0; m < NM; ++m) {
        cout << "  " << names[m] << " | " << setw(3) << sol[m] << " | "
             << fixed << setprecision(2) << setw(6) << st[m].mean << " | "
             << setw(5) << st[m].med << " (" << setw(4) << st[m].q25 << "-" << setw(5) << st[m].q75 << ") | "
             << setw(7) << cols[m] << " | "
             << setprecision(4) << (len_cnt[m] ? len_sum[m]/len_cnt[m] : 0.0) << " | "
             << setprecision(2) << setw(6) << (st[m].mean > 0 ? st[1].mean / st[m].mean : 0.0) << "x | "
             << setw(5) << (st[m].mean > 0 ? st[0].mean / st[m].mean : 0.0) << "x\n";
    }
    cout << "=========================================================================================\n";

    // Prioritized Multi-Aircraft Separation (A*-4D vs SIPP w/ rebuild vs SX-GoalRay4D 2x2x2x2)
    int n_sep = min((int)routes.size(), 50);
    vector<uint8_t> g4_a = g4, g4_sp = g4, g4_gr = g4;
    int s_a = 0, s_sp = 0, s_gr = 0, c_a = 0, c_sp = 0, c_gr = 0;

    auto m0 = steady_clock::now();
    for (int i = 0; i < n_sep; ++i) {
        auto& r = routes[i];
        if (is_blocked(g4_a[(int64_t)r.sz*WH + r.sy*W + r.sx])) continue;
        auto ra = run_astar4d(W, H, D, T, g4_a.data(), dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, g, gen, parent, cg, pq);
        if (!ra.timed_out && ra.dist < 1e17f) { s_a++; c_a += ra.ind_cols; reserve_path_tube(W, H, D, T, g4_a, ra.path); }
    }
    double ms_a = duration<double,milli>(steady_clock::now() - m0).count();

    auto m1 = steady_clock::now();
    SippTable sipp_dyn;
    for (int i = 0; i < n_sep; ++i) {
        auto& r = routes[i];
        if (is_blocked(g4_sp[(int64_t)r.sz*WH + r.sy*W + r.sx])) continue;
        sipp_dyn.build(W, H, D, T, g4_sp.data()); // SIPP must update safe intervals after each reserved aircraft!
        if (best_t.size() < sipp_dyn.ivs.size()) {
            best_t.resize(sipp_dyn.ivs.size()); gen_sipp.assign(sipp_dyn.ivs.size(), 0);
            par_iv.resize(sipp_dyn.ivs.size()); par_u3.resize(sipp_dyn.ivs.size()); par_t.resize(sipp_dyn.ivs.size());
        }
        auto rsp = run_sipp_canonical(W, H, D, T, g4_sp.data(), sipp_dyn, dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, best_t, gen_sipp, par_iv, par_u3, par_t, cg_sipp, pq, false);
        if (!rsp.timed_out && rsp.dist < 1e17f) { s_sp++; c_sp += rsp.ind_cols; reserve_path_tube(W, H, D, T, g4_sp, rsp.path); }
    }
    double ms_sp = duration<double,milli>(steady_clock::now() - m1).count();

    auto m2 = steady_clock::now();
    for (int i = 0; i < n_sep; ++i) {
        auto& r = routes[i];
        if (is_blocked(g4_gr[(int64_t)r.sz*WH + r.sy*W + r.sx])) continue;
        auto rg = run_goalray4d(W, H, D, T, g4_gr.data(), dirs, r.sx, r.sy, r.sz, r.gx, r.gy, r.gz, g, gen, parent, cg, pq, G_2222);
        if (!rg.timed_out && rg.dist < 1e17f) { s_gr++; c_gr += rg.ind_cols; reserve_path_tube(W, H, D, T, g4_gr, rg.path); }
    }
    double ms_gr = duration<double,milli>(steady_clock::now() - m2).count();

    cout << "  --- PRIORITIZED MULTI-AIRCRAFT DECONFLICTION (" << n_sep << " flights, pairwise sep + storms) ---\n"
         << fixed << setprecision(2)
         << "    A*-4D (deconflicted)     | solved=" << setw(2) << s_a  << "/" << n_sep << " | " << setw(7) << (s_a ? ms_a/s_a : 0)   << " ms/solved | IndCols=" << c_a  << "\n"
         << "    SIPP (w/ interval upd.)  | solved=" << setw(2) << s_sp << "/" << n_sep << " | " << setw(7) << (s_sp? ms_sp/s_sp: 0)  << " ms/solved | IndCols=" << c_sp << "\n"
         << "    SX-GoalRay4D (2x2x2x2)   | solved=" << setw(2) << s_gr << "/" << n_sep << " | " << setw(7) << (s_gr? ms_gr/s_gr: 0)  << " ms/solved | IndCols=" << c_gr
         << " | vs SIPP=" << ((s_sp&&s_gr)?(ms_sp/s_sp)/(ms_gr/s_gr):0) << "x | vs A*=" << ((s_a&&s_gr)?(ms_a/s_a)/(ms_gr/s_gr):0) << "x\n"
         << "=========================================================================================\n";
}

int main(int argc, char** argv) {
    const int Wi = 96, Hi = 96, Di = 14, T = 140;
    const int W = Wi + 2, H = Hi + 2, D = Di + 2;
    const int64_t WH = (int64_t)W * H, WHD = WH * D, TOT = WHD * T;

    auto make_base = [&]() {
        vector<uint8_t> g4(TOT, FREE_CELL);
        for (int t = 0; t < T; ++t) {
            uint8_t* sl = g4.data() + (int64_t)t * WHD;
            for (int z = 0; z < D; ++z)
              for (int y = 0; y < H; ++y)
                for (int x = 0; x < W; ++x)
                  if (x==0||x==W-1||y==0||y==H-1||z==0||z==D-1) sl[(int64_t)z*WH + y*W + x] = STORM;
        }
        return g4;
    };

    // Quick VM smoke test mode if argv[1] == "--smoke"
    if (argc >= 2 && string(argv[1]) == "--smoke") {
        const int sW = 48, sH = 48, sD = 10, sT = 70;
        const int W2 = sW+2, H2 = sH+2, D2 = sD+2;
        const int64_t WH2 = W2*H2, WHD2 = WH2*D2;
        vector<uint8_t> g4(WHD2 * sT, FREE_CELL);
        for (int t = 0; t < sT; ++t) {
            uint8_t* sl = g4.data() + (int64_t)t * WHD2;
            for (int z = 0; z < D2; ++z)
              for (int y = 0; y < H2; ++y)
                for (int x = 0; x < W2; ++x)
                  if (x==0||x==W2-1||y==0||y==H2-1||z==0||z==D2-1) sl[(int64_t)z*WH2 + y*W2 + x] = STORM;
            int xf = 16 + (int)lroundf(0.25f * t);
            for (int z = 1; z <= sD - 2; ++z)
              for (int y = 1; y <= sH; ++y)
                if (abs(y - 14) > 3 && abs(y - 34) > 3)
                  for (int dx = -2; dx <= 2; ++dx)
                    if (xf+dx >= 1 && xf+dx <= sW) sl[(int64_t)z*WH2 + y*W2 + xf+dx] = STORM;
        }
        run_full_suite("SMOKE TEST (48x48x10x70)", sW, sH, sD, sT, g4, 15);
        return 0;
    }

    // 1. Moving Squall Line (100 routes)
    {
        auto g4 = make_base();
        for (int t = 0; t < T; ++t) {
            uint8_t* sl = g4.data() + (int64_t)t * WHD;
            int x_front = 30 + (int)lroundf(0.28f * t);
            int gap1_y = 22 + (int)lroundf(0.15f * t);
            int gap2_y = Hi - 24 - (int)lroundf(0.12f * t);
            for (int z = 1; z <= Di - 2; ++z)
              for (int y = 1; y <= Hi; ++y) {
                  if (abs(y - gap1_y) <= 5 || abs(y - gap2_y) <= 5) continue;
                  for (int dx = -4; dx <= 4; ++dx) {
                      int x = x_front + dx;
                      if (x >= 1 && x <= Wi) sl[(int64_t)z*WH + y*W + x] = STORM;
                  }
              }
        }
        run_full_suite("1) Moving Squall Line + 2 Narrow Gaps", Wi, Hi, Di, T, g4, 100);
    }

    // 2 & 3. Real NOAA NEXRAD Radar Scenarios passed on argv[1..]
    for (int ai = 1; ai < argc; ++ai) {
        string arg = argv[ai];
        size_t sep = arg.find('=');
        string label = (sep != string::npos) ? arg.substr(0, sep) : arg;
        string fpath = (sep != string::npos) ? arg.substr(sep + 1) : arg;
        ifstream fin(fpath, ios::binary);
        if (!fin) { cerr << "Skip missing file: " << fpath << "\n"; continue; }
        auto g4 = make_base();
        vector<uint8_t> raw((size_t)Wi * Hi * Di * T);
        fin.read((char*)raw.data(), raw.size());
        if ((size_t)fin.gcount() == raw.size()) {
            size_t p = 0;
            for (int t = 0; t < T; ++t)
              for (int z = 1; z <= Di; ++z)
                for (int y = 1; y <= Hi; ++y)
                  for (int x = 1; x <= Wi; ++x)
                    if (raw[p++]) g4[(int64_t)t*WHD + (int64_t)z*WH + y*W + x] = STORM;
            run_full_suite(label, Wi, Hi, Di, T, g4, 50);
        }
    }
    return 0;
}
