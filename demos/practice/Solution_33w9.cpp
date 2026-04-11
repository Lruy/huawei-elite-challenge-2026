#include <bits/stdc++.h>
using namespace std;

using ld = double;

static const ld EPS  = 1e-9;
static const ld GEPS = 1e-8;
static const ld INF  = 1e100;

struct Point {
    ld x, y;
};

struct Vec {
    ld x, y;
    Vec() {}
    Vec(ld _x, ld _y) : x(_x), y(_y) {}
    inline ld len2() const { return x * x + y * y; }
};

static inline Vec operator-(Point a, Point b) { return Vec(a.x - b.x, a.y - b.y); }
static inline Point operator+(Point a, Vec v) { return {a.x + v.x, a.y + v.y}; }
static inline Point operator-(Point a, Vec v) { return {a.x - v.x, a.y - v.y}; }
static inline Vec operator+(Vec a, Vec b) { return Vec(a.x + b.x, a.y + b.y); }
static inline Vec operator-(Vec a, Vec b) { return Vec(a.x - b.x, a.y - b.y); }
static inline Vec operator*(Vec a, ld k) { return Vec(a.x * k, a.y * k); }
static inline Vec operator/(Vec a, ld k) { return Vec(a.x / k, a.y / k); }

static inline ld dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y; }
static inline ld cross(Vec a, Vec b) { return a.x * b.y - a.y * b.x; }
static inline ld cross(Point a, Point b, Point c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

struct AABB { ld minX, minY, maxX, maxY; };

static inline bool samePoint(Point a, Point b) {
    return fabs(a.x - b.x) <= GEPS && fabs(a.y - b.y) <= GEPS;
}

static inline ld polygonArea2(const vector<Point>& p) {
    ld s = 0;
    Point p0 = p.back();
    for (const auto& p1 : p) {
        s += p0.x * p1.y - p0.y * p1.x;
        p0 = p1;
    }
    return s;
}

static inline AABB getBox(const vector<Point>& poly) {
    AABB box{INF, INF, -INF, -INF};
    for (const auto& p : poly) {
        if (p.x < box.minX) box.minX = p.x;
        if (p.y < box.minY) box.minY = p.y;
        if (p.x > box.maxX) box.maxX = p.x;
        if (p.y > box.maxY) box.maxY = p.y;
    }
    return box;
}

static inline ld dist2PointPoint(Point a, Point b) {
    ld dx = a.x - b.x, dy = a.y - b.y;
    return dx * dx + dy * dy;
}

static inline Point projectPointToSegment(Point p, Point a, Point b) {
    ld abx = b.x - a.x, aby = b.y - a.y;
    ld d2 = abx * abx + aby * aby;
    if (d2 <= EPS) return a;
    ld t = ((p.x - a.x) * abx + (p.y - a.y) * aby) / d2;
    if (t < 0.0) t = 0.0;
    else if (t > 1.0) t = 1.0;
    return {a.x + abx * t, a.y + aby * t};
}

static inline ld dist2PointSegment(Point p, Point a, Point b) {
    return dist2PointPoint(p, projectPointToSegment(p, a, b));
}

static inline bool segmentIntersectionPoint(
    const Point& a, const Point& b,
    const Point& c, const Point& d,
    Point& out
) {
    if (min(a.x, b.x) > max(c.x, d.x) + GEPS || max(a.x, b.x) < min(c.x, d.x) - GEPS ||
        min(a.y, b.y) > max(c.y, d.y) + GEPS || max(a.y, b.y) < min(c.y, d.y) - GEPS) {
        return false;
    }
    Vec ab = b - a, cd = d - c;
    ld den = cross(ab, cd);
    if (fabs(den) <= 1e-14) return false;
    Vec ac = c - a;
    ld t = cross(ac, cd) / den;
    ld u = cross(ac, ab) / den;
    if (t < -GEPS || t > 1 + GEPS || u < -GEPS || u > 1 + GEPS) return false;
    out = a + ab * t;
    return true;
}

static vector<Point> normalizePolygon(vector<Point> poly) {
    if (poly.empty()) return poly;
    if (poly.size() >= 2 && samePoint(poly.front(), poly.back())) poly.pop_back();

    vector<Point> tmp;
    tmp.reserve(poly.size());
    for (auto& p : poly) {
        if (tmp.empty() || !samePoint(tmp.back(), p)) tmp.push_back(p);
    }
    if (tmp.size() >= 2 && samePoint(tmp.front(), tmp.back())) tmp.pop_back();

    bool changed = true;
    while (changed && tmp.size() >= 3) {
        changed = false;
        vector<Point> res;
        int n = (int)tmp.size();
        res.reserve(n);
        for (int i = 0; i < n; ++i) {
            Point a = tmp[(i - 1 + n) % n];
            Point b = tmp[i];
            Point c = tmp[(i + 1) % n];
            Vec ab = b - a;
            Vec bc = c - b;
            ld lab2 = ab.len2(), lbc2 = bc.len2();
            if (lab2 <= 1e-18 || lbc2 <= 1e-18) {
                changed = true;
                continue;
            }
            ld cr = fabs(cross(ab, bc));
            ld scale2 = lab2 * lbc2;
            if (cr * cr <= 1e-26 * max<ld>(1.0, scale2) && dot(ab, bc) >= -GEPS) {
                changed = true;
                continue;
            }
            res.push_back(b);
        }
        tmp.swap(res);
    }
    if (tmp.size() >= 3 && polygonArea2(tmp) < 0) reverse(tmp.begin(), tmp.end());
    return tmp;
}

static vector<vector<Point>> triangulate(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    vector<vector<Point>> tris;
    int n = (int)poly.size();
    if (n < 3) return tris;
    if (n == 3) {
        tris.push_back(poly);
        return tris;
    }

    vector<int> id(n);
    iota(id.begin(), id.end(), 0);

    auto isEar = [&](int ii, const vector<int>& cur, ld tol) -> bool {
        int m = (int)cur.size();
        int prv = cur[(ii - 1 + m) % m];
        int mid = cur[ii];
        int nxt = cur[(ii + 1) % m];
        const Point &a = poly[prv], &b = poly[mid], &c = poly[nxt];
        if (cross(a, b, c) <= tol) return false;
        ld minX = min({a.x, b.x, c.x}) - GEPS, maxX = max({a.x, b.x, c.x}) + GEPS;
        ld minY = min({a.y, b.y, c.y}) - GEPS, maxY = max({a.y, b.y, c.y}) + GEPS;
        for (int jj = 0; jj < m; ++jj) {
            int k = cur[jj];
            if (k == prv || k == mid || k == nxt) continue;
            const Point& pk = poly[k];
            if (pk.x < minX || pk.x > maxX || pk.y < minY || pk.y > maxY) continue;
            if (cross(a, b, pk) >= -1e-9 &&
                cross(b, c, pk) >= -1e-9 &&
                cross(c, a, pk) >= -1e-9) return false;
        }
        return true;
    };

    int guard = 0;
    while ((int)id.size() > 3 && guard < n * 100) {
        ++guard;
        bool cut = false;
        for (int i = 0; i < (int)id.size(); ++i) {
            if (isEar(i, id, 1e-9)) {
                int m = (int)id.size();
                tris.push_back({
                    poly[id[(i - 1 + m) % m]],
                    poly[id[i]],
                    poly[id[(i + 1) % m]]
                });
                id.erase(id.begin() + i);
                cut = true;
                break;
            }
        }
        if (!cut) {
            for (int i = 0; i < (int)id.size(); ++i) {
                int m = (int)id.size();
                int prv = id[(i - 1 + m) % m];
                int mid = id[i];
                int nxt = id[(i + 1) % m];
                if (cross(poly[prv], poly[mid], poly[nxt]) > -1e-6) {
                    tris.push_back({poly[prv], poly[mid], poly[nxt]});
                    id.erase(id.begin() + i);
                    cut = true;
                    break;
                }
            }
        }
        if (!cut) {
            tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
            id.erase(id.begin() + 1);
        }
    }
    if ((int)id.size() == 3) tris.push_back({poly[id[0]], poly[id[1]], poly[id[2]]});
    return tris;
}

static bool isConvexCCWPolygon(const vector<Point>& poly) {
    int n = (int)poly.size();
    if (n < 3) return false;
    for (int i = 0; i < n; ++i) {
        if (cross(poly[i], poly[(i + 1) % n], poly[(i + 2) % n]) <= 1e-9) return false;
    }
    return true;
}

static bool getMergedPolygonIfConvex(
    const vector<int>& pa,
    const vector<int>& pb,
    const vector<Point>& verts,
    vector<int>& out
) {
    int na = (int)pa.size(), nb = (int)pb.size();
    vector<pair<int,int>> sharedEdgesA;
    for (int i = 0; i < na; ++i) {
        int a1 = pa[i], a2 = pa[(i + 1) % na];
        for (int j = 0; j < nb; ++j) {
            if (a1 == pb[(j + 1) % nb] && a2 == pb[j]) sharedEdgesA.push_back({i, j});
        }
    }
    if (sharedEdgesA.empty()) return false;

    int ia = sharedEdgesA[0].first;
    int a_u = pa[ia];
    int a_v = pa[(ia + 1) % na];
    int cur = (ia + 1) % na;
    vector<int> poly;
    while (true) {
        poly.push_back(pa[cur]);
        if (pa[cur] == a_u) break;
        cur = (cur + 1) % na;
    }

    int startB = -1;
    for (int j = 0; j < nb; ++j) {
        if (pb[j] == a_u && pb[(j + 1) % nb] != a_v) {
            startB = j;
            break;
        }
    }
    if (startB == -1) return false;

    cur = (startB + 1) % nb;
    while (true) {
        if (pb[cur] == a_v) break;
        poly.push_back(pb[cur]);
        cur = (cur + 1) % nb;
        if (cur == (startB + 1) % nb) return false;
    }

    vector<int> cleaned;
    cleaned.reserve(poly.size());
    for (int id : poly) {
        if (cleaned.empty() || cleaned.back() != id) cleaned.push_back(id);
    }
    if (cleaned.size() >= 2 && cleaned.front() == cleaned.back()) cleaned.pop_back();
    if ((int)cleaned.size() < 3) return false;

    vector<Point> cand;
    cand.reserve(cleaned.size());
    for (int id : cleaned) cand.push_back(verts[id]);
    cand = normalizePolygon(cand);
    if ((int)cand.size() != (int)cleaned.size() || !isConvexCCWPolygon(cand)) return false;
    out = cleaned;
    return true;
}

static vector<vector<Point>> convexDecomposeGreedy(const vector<Point>& inputPoly) {
    vector<Point> poly = normalizePolygon(inputPoly);
    auto tris = triangulate(poly);
    if (tris.empty()) return {};

    auto findIndex = [&](const Point& p) {
        for (int i = 0; i < (int)poly.size(); ++i) {
            if (samePoint(poly[i], p)) return i;
        }
        return -1;
    };

    vector<vector<int>> pieces;
    pieces.reserve(tris.size());
    for (auto& tri : tris) {
        vector<int> ids;
        bool ok = true;
        for (auto& p : tri) {
            int idx = findIndex(p);
            if (idx == -1) {
                ok = false;
                break;
            }
            ids.push_back(idx);
        }
        if (ok) pieces.push_back(ids);
    }

    bool changed = true;
    while (changed) {
        changed = false;
        int P = (int)pieces.size();
        for (int i = 0; i < P && !changed; ++i) {
            if (pieces[i].empty()) continue;
            for (int j = i + 1; j < P && !changed; ++j) {
                if (pieces[j].empty()) continue;
                vector<int> merged;
                if (getMergedPolygonIfConvex(pieces[i], pieces[j], poly, merged)) {
                    pieces[i] = merged;
                    pieces[j].clear();
                    changed = true;
                }
            }
        }
        if (changed) {
            vector<vector<int>> np;
            np.reserve(pieces.size());
            for (auto& pc : pieces) if (!pc.empty()) np.push_back(pc);
            pieces.swap(np);
        }
    }

    vector<vector<Point>> res;
    for (auto& ids : pieces) {
        vector<Point> part;
        part.reserve(ids.size());
        for (int id : ids) part.push_back(poly[id]);
        part = normalizePolygon(part);
        if (part.size() >= 3 && fabs(polygonArea2(part)) > GEPS) res.push_back(part);
    }
    return res.empty() ? tris : res;
}

static vector<Point> convexPairNFP(const vector<Point>& A, const vector<Point>& B) {
    int n = (int)A.size(), m = (int)B.size();
    if (n == 0 || m == 0) return {};

    int startA = 0, startB = 0;
    for (int i = 1; i < n; ++i) {
        if (A[i].y < A[startA].y - GEPS ||
            (fabs(A[i].y - A[startA].y) <= GEPS && A[i].x < A[startA].x)) {
            startA = i;
        }
    }
    for (int i = 1; i < m; ++i) {
        if (B[i].y > B[startB].y + GEPS ||
            (fabs(B[i].y - B[startB].y) <= GEPS && B[i].x > B[startB].x)) {
            startB = i;
        }
    }

    vector<Vec> edgesA(n), edgesB(m);
    for (int i = 0; i < n; ++i) edgesA[i] = A[(i + 1) % n] - A[i];
    for (int i = 0; i < m; ++i) edgesB[i] = B[i] - B[(i + 1) % m];

    vector<Point> res;
    res.reserve(n + m);

    Point curr = {A[startA].x - B[startB].x, A[startA].y - B[startB].y};
    res.push_back(curr);

    int i = startA, j = startB, countA = 0, countB = 0;
    while (countA < n || countB < m) {
        if (countA == n) {
            curr = curr + edgesB[j];
            if (++j == m) j = 0;
            countB++;
        } else if (countB == m) {
            curr = curr + edgesA[i];
            if (++i == n) i = 0;
            countA++;
        } else {
            if (cross(edgesA[i], edgesB[j]) >= 0) {
                curr = curr + edgesA[i];
                if (++i == n) i = 0;
                countA++;
            } else {
                curr = curr + edgesB[j];
                if (++j == m) j = 0;
                countB++;
            }
        }
        if (countA < n || countB < m) res.push_back(curr);
    }
    return normalizePolygon(res);
}

class MTVSolver {
    struct RawEdge {
        Point a, b;
        Vec outN;
        int nfp_idx;
        ld minX, maxX, minY, maxY;
    };

    struct TempEdge {
        ld minX, maxX, minY, maxY;
        ld ax, ay, abx, aby, invLen2;
        int nfp_idx;
    };

    // 核心优化：彻底抹除 float 的转换损耗，保障绝对精度
    struct NFPHeader {
        ld minX, maxX, minY, maxY;
        int pt_start, pt_count;
        int idx_start, idx_count;
    };

    vector<ld> edgeMinX, edgeMaxX, edgeMinY, edgeMaxY;
    vector<ld> g_ax, g_ay, g_abx, g_aby, g_abx_inv, g_aby_inv;

    vector<NFPHeader> nfps_flat;
    vector<Point> nfps_points;
    vector<int> nfps_indices;

    vector<int> nfpBucketStart, nfpBucketEnd, nfpOrder;
    ld nfpBucketMinX = 0, nfpBucketMaxX = 0, nfpBucketW = 1.0;
    int nfpBucketCnt = 1;

    ld max_span_x = 0;
    ld global_minX = INF, global_maxX = -INF, global_minY = INF, global_maxY = -INF;

    static inline int fastBucket(ld x, ld minX, ld invW, int bucketCnt) {
        int id = (int)((x - minX) * invW);
        if (id < 0) id = 0;
        else if (id >= bucketCnt) id = bucketCnt - 1;
        return id;
    }

    void buildNfpBuckets() {
        int n = (int)nfps_flat.size();
        if (n == 0) {
            nfpBucketCnt = 1;
            nfpBucketStart.assign(1, 0);
            nfpBucketEnd.assign(1, 0);
            return;
        }

        nfpBucketMinX = global_minX;
        nfpBucketMaxX = global_maxX;
        ld span = max<ld>(1e-6, nfpBucketMaxX - nfpBucketMinX);
        nfpBucketCnt = max(16, min(512, n * 4));
        nfpBucketW = span / nfpBucketCnt;
        ld invW = 1.0 / nfpBucketW;

        vector<vector<int>> buckets(nfpBucketCnt);
        for (int i = 0; i < n; ++i) {
            int l = fastBucket(nfps_flat[i].minX, nfpBucketMinX, invW, nfpBucketCnt);
            int r = fastBucket(nfps_flat[i].maxX, nfpBucketMinX, invW, nfpBucketCnt);
            for (int b = l; b <= r; ++b) buckets[b].push_back(i);
        }

        nfpBucketStart.resize(nfpBucketCnt);
        nfpBucketEnd.resize(nfpBucketCnt);
        nfpOrder.clear();
        for (int b = 0; b < nfpBucketCnt; ++b) {
            auto& vec = buckets[b];
            sort(vec.begin(), vec.end());
            vec.erase(unique(vec.begin(), vec.end()), vec.end());
            nfpBucketStart[b] = (int)nfpOrder.size();
            for (int x : vec) nfpOrder.push_back(x);
            nfpBucketEnd[b] = (int)nfpOrder.size();
        }
    }

    inline bool pointInConvexNFP(int nfpId, ld px, ld py) const {
        const NFPHeader& nd = nfps_flat[nfpId];
        if (px < nd.minX || px > nd.maxX || py < nd.minY || py > nd.maxY) return false;

        const Point* r = &nfps_points[nd.pt_start];
        int sz = nd.pt_count;
        ld p0x = r[sz - 1].x, p0y = r[sz - 1].y;
        for (int j = 0; j < sz; ++j) {
            ld p1x = r[j].x, p1y = r[j].y;
            if ((p1x - p0x) * (py - p0y) - (p1y - p0y) * (px - p0x) < -1e-7) return false;
            p0x = p1x;
            p0y = p1y;
        }
        return true;
    }

    bool isInsideGlobal(ld px, ld py, int& out_nfp) const {
        if (nfps_flat.empty()) return false;
        ld invW = 1.0 / nfpBucketW;
        int bid = fastBucket(px, nfpBucketMinX, invW, nfpBucketCnt);
        int st = nfpBucketStart[bid], ed = nfpBucketEnd[bid];
        for (int i = st; i < ed; ++i) {
            int id = nfpOrder[i];
            if (pointInConvexNFP(id, px, py)) {
                out_nfp = id;
                return true;
            }
        }
        return false;
    }

    static inline void processGeomIndex(
        int idx,
        ld px, ld py,
        const ld* __restrict ax_arr,
        const ld* __restrict ay_arr,
        const ld* __restrict abx_arr,
        const ld* __restrict aby_arr,
        const ld* __restrict abx_inv_arr,
        const ld* __restrict aby_inv_arr,
        ld& bestD2, ld& bestPx, ld& bestPy
    ) {
        ld dx = px - ax_arr[idx];
        ld dy = py - ay_arr[idx];
        ld t = dx * abx_inv_arr[idx] + dy * aby_inv_arr[idx];
        if (t < 0.0) t = 0.0;
        else if (t > 1.0) t = 1.0;

        ld cur_dx = dx - abx_arr[idx] * t;
        ld cur_dy = dy - aby_arr[idx] * t;
        ld d2 = cur_dx * cur_dx + cur_dy * cur_dy;
        if (__builtin_expect(d2 < bestD2, 0)) {
            bestD2 = d2;
            bestPx = ax_arr[idx] + abx_arr[idx] * t;
            bestPy = ay_arr[idx] + aby_arr[idx] * t;
        }
    }

public:
    MTVSolver(const vector<Point>& polyA0, const vector<Point>& polyB0) {
        auto partsA = convexDecomposeGreedy(polyA0);
        auto partsB = convexDecomposeGreedy(polyB0);
        if (partsA.empty() && polyA0.size() >= 3) partsA.push_back(polyA0);
        if (partsB.empty() && polyB0.size() >= 3) partsB.push_back(polyB0);

        struct RawNFP {
            vector<Point> ring;
            vector<int> local_indices;
            ld minX, maxX, minY, maxY;
        };
        vector<RawNFP> temp_raw_nfps;
        temp_raw_nfps.reserve(partsA.size() * partsB.size());

        for (auto& pa : partsA) {
            for (auto& pb : partsB) {
                auto ring = convexPairNFP(pa, pb);
                if (ring.size() >= 3 && fabs(polygonArea2(ring)) > GEPS) {
                    AABB b = getBox(ring);
                    temp_raw_nfps.push_back({
                        std::move(ring), {},
                        b.minX - 1e-4, b.maxX + 1e-4,
                        b.minY - 1e-4, b.maxY + 1e-4
                    });
                    if (b.minX < global_minX) global_minX = b.minX;
                    if (b.maxX > global_maxX) global_maxX = b.maxX;
                    if (b.minY < global_minY) global_minY = b.minY;
                    if (b.maxY > global_maxY) global_maxY = b.maxY;
                }
            }
        }

        vector<RawEdge> all_edges;
        for (int i = 0; i < (int)temp_raw_nfps.size(); ++i) {
            int sz = (int)temp_raw_nfps[i].ring.size();
            all_edges.reserve(all_edges.size() + sz);
            for (int j = 0; j < sz; ++j) {
                Point p1 = temp_raw_nfps[i].ring[j];
                Point p2 = temp_raw_nfps[i].ring[(j + 1) % sz];
                Vec e = p2 - p1;
                ld l2 = e.len2();
                if (l2 > EPS) {
                    ld l = sqrt(l2);
                    all_edges.push_back({
                        p1, p2, Vec(e.y / l, -e.x / l), i,
                        min(p1.x, p2.x), max(p1.x, p2.x),
                        min(p1.y, p2.y), max(p1.y, p2.y)
                    });
                }
            }
        }

        vector<TempEdge> temp_global_edges;
        int num_all_edges = (int)all_edges.size();

        if (num_all_edges > 0) {
            ld edgeGlobalMinX = INF, edgeGlobalMaxX = -INF;
            for (const auto& e : all_edges) {
                if (e.minX < edgeGlobalMinX) edgeGlobalMinX = e.minX;
                if (e.maxX > edgeGlobalMaxX) edgeGlobalMaxX = e.maxX;
            }

            int bucketCnt = max(32, min(2048, num_all_edges * 2));
            ld span = max<ld>(1e-6, edgeGlobalMaxX - edgeGlobalMinX);
            ld bucketW = span / bucketCnt;
            ld invBucketW = 1.0 / bucketW;

            vector<vector<int>> edgeBuckets(bucketCnt);
            for (int i = 0; i < num_all_edges; ++i) {
                int l = fastBucket(all_edges[i].minX, edgeGlobalMinX, invBucketW, bucketCnt);
                int r = fastBucket(all_edges[i].maxX, edgeGlobalMinX, invBucketW, bucketCnt);
                for (int b = l; b <= r; ++b) edgeBuckets[b].push_back(i);
            }

            vector<int> mark(num_all_edges, -1);

            for (int i = 0; i < num_all_edges; ++i) {
                const auto& edge = all_edges[i];
                vector<pair<ld, Point>> split_points;
                split_points.reserve(8);
                split_points.emplace_back(0.0, edge.a);
                split_points.emplace_back(1.0, edge.b);

                ld abx = edge.b.x - edge.a.x;
                ld aby = edge.b.y - edge.a.y;
                ld l2 = abx * abx + aby * aby;
                if (l2 <= 1e-18) continue;

                int bl = fastBucket(edge.minX, edgeGlobalMinX, invBucketW, bucketCnt);
                int br = fastBucket(edge.maxX, edgeGlobalMinX, invBucketW, bucketCnt);

                for (int b = bl; b <= br; ++b) {
                    for (int j : edgeBuckets[b]) {
                        if (j == i) continue;
                        if (mark[j] == i) continue;
                        mark[j] = i;

                        const auto& other = all_edges[j];
                        if (edge.nfp_idx == other.nfp_idx) continue;
                        if (edge.minX > other.maxX + GEPS || edge.maxX < other.minX - GEPS ||
                            edge.minY > other.maxY + GEPS || edge.maxY < other.minY - GEPS) continue;

                        Point ip;
                        if (segmentIntersectionPoint(edge.a, edge.b, other.a, other.b, ip)) {
                            ld t = ((ip.x - edge.a.x) * abx + (ip.y - edge.a.y) * aby) / l2;
                            if (t > 1e-13 && t < 1.0 - 1e-13) split_points.emplace_back(t, ip);
                        }

                        ld d2a = dist2PointSegment(other.a, edge.a, edge.b);
                        if (d2a < 1e-9) {
                            ld t = ((other.a.x - edge.a.x) * abx + (other.a.y - edge.a.y) * aby) / l2;
                            if (t > 1e-13 && t < 1.0 - 1e-13) split_points.emplace_back(t, other.a);
                        }

                        ld d2b = dist2PointSegment(other.b, edge.a, edge.b);
                        if (d2b < 1e-9) {
                            ld t = ((other.b.x - edge.a.x) * abx + (other.b.y - edge.a.y) * aby) / l2;
                            if (t > 1e-13 && t < 1.0 - 1e-13) split_points.emplace_back(t, other.b);
                        }
                    }
                }

                sort(split_points.begin(), split_points.end(),
                     [](const pair<ld, Point>& A, const pair<ld, Point>& B) { return A.first < B.first; });

                int uniqSz = 0;
                for (int k = 0; k < (int)split_points.size(); ++k) {
                    if (uniqSz == 0 || split_points[k].first - split_points[uniqSz - 1].first > 1e-13) {
                        split_points[uniqSz++] = split_points[k];
                    }
                }
                split_points.resize(uniqSz);

                auto checkInRawNfps = [&](ld cx, ld cy) -> bool {
                    for (int r_i = 0; r_i < (int)temp_raw_nfps.size(); ++r_i) {
                        const auto& rn = temp_raw_nfps[r_i];
                        if (cx < rn.minX || cx > rn.maxX || cy < rn.minY || cy > rn.maxY) continue;
                        const Point* r = rn.ring.data();
                        int r_sz = (int)rn.ring.size();
                        ld p0x = r[r_sz - 1].x, p0y = r[r_sz - 1].y;
                        bool inside = true;
                        for (int j = 0; j < r_sz; ++j) {
                            ld p1x = r[j].x, p1y = r[j].y;
                            if ((p1x - p0x) * (cy - p0y) - (p1y - p0y) * (cx - p0x) < -1e-7) {
                                inside = false;
                                break;
                            }
                            p0x = p1x;
                            p0y = p1y;
                        }
                        if (inside) return true;
                    }
                    return false;
                };

                for (int k = 0; k + 1 < (int)split_points.size(); ++k) {
                    Point p1 = split_points[k].second;
                    Point p2 = split_points[k + 1].second;
                    ld midx = (p1.x + p2.x) * 0.5;
                    ld midy = (p1.y + p2.y) * 0.5;

                    bool keep = false;
                    {
                        ld px_out = midx + edge.outN.x * 1e-5;
                        ld py_out = midy + edge.outN.y * 1e-5;
                        ld px_in  = midx - edge.outN.x * 1e-5;
                        ld py_in  = midy - edge.outN.y * 1e-5;
                        if (!checkInRawNfps(px_out, py_out) || !checkInRawNfps(px_in, py_in)) keep = true;
                    }
                    if (!keep) {
                        ld px_out = midx + edge.outN.x * 1e-7;
                        ld py_out = midy + edge.outN.y * 1e-7;
                        ld px_in  = midx - edge.outN.x * 1e-7;
                        ld py_in  = midy - edge.outN.y * 1e-7;
                        if (!checkInRawNfps(px_out, py_out) || !checkInRawNfps(px_in, py_in)) keep = true;
                    }
                    if (!keep) {
                        ld px_out = midx + edge.outN.x * 1e-9;
                        ld py_out = midy + edge.outN.y * 1e-9;
                        ld px_in  = midx - edge.outN.x * 1e-9;
                        ld py_in  = midy - edge.outN.y * 1e-9;
                        if (!checkInRawNfps(px_out, py_out) || !checkInRawNfps(px_in, py_in)) keep = true;
                    }

                    if (keep) {
                        Vec ab_vec = p2 - p1;
                        ld cur_l2 = ab_vec.len2();
                        if (cur_l2 > 1e-18) {
                            temp_global_edges.push_back({
                                min(p1.x, p2.x), max(p1.x, p2.x),
                                min(p1.y, p2.y), max(p1.y, p2.y),
                                p1.x, p1.y, ab_vec.x, ab_vec.y, 1.0 / cur_l2, edge.nfp_idx
                            });
                        }
                    }
                }
            }
        }

        for (auto& te : temp_global_edges) {
            ld spanx = te.maxX - te.minX;
            if (spanx > max_span_x) max_span_x = spanx;
        }

        sort(temp_global_edges.begin(), temp_global_edges.end(),
             [](const TempEdge& a, const TempEdge& b) { return a.minX < b.minX; });

        int sz = (int)temp_global_edges.size();
        edgeMinX.resize(sz);
        edgeMaxX.resize(sz);
        edgeMinY.resize(sz);
        edgeMaxY.resize(sz);
        g_ax.resize(sz);
        g_ay.resize(sz);
        g_abx.resize(sz);
        g_aby.resize(sz);
        g_abx_inv.resize(sz);
        g_aby_inv.resize(sz);

        for (int i = 0; i < sz; ++i) {
            const auto& te = temp_global_edges[i];
            edgeMinX[i] = te.minX - 1e-4;
            edgeMaxX[i] = te.maxX + 1e-4;
            edgeMinY[i] = te.minY - 1e-4;
            edgeMaxY[i] = te.maxY + 1e-4;
            g_ax[i] = te.ax;
            g_ay[i] = te.ay;
            g_abx[i] = te.abx;
            g_aby[i] = te.aby;
            g_abx_inv[i] = te.abx * te.invLen2;
            g_aby_inv[i] = te.aby * te.invLen2;
            temp_raw_nfps[te.nfp_idx].local_indices.push_back(i);
        }

        sort(temp_raw_nfps.begin(), temp_raw_nfps.end(),
             [](const RawNFP& a, const RawNFP& b) { return a.minX < b.minX; });

        nfps_flat.reserve(temp_raw_nfps.size());
        for (auto& tn : temp_raw_nfps) {
            NFPHeader hdr;
            hdr.minX = tn.minX;
            hdr.maxX = tn.maxX;
            hdr.minY = tn.minY;
            hdr.maxY = tn.maxY;

            hdr.pt_start = (int)nfps_points.size();
            hdr.pt_count = (int)tn.ring.size();
            for (auto p : tn.ring) nfps_points.push_back(p);

            hdr.idx_start = (int)nfps_indices.size();
            hdr.idx_count = (int)tn.local_indices.size();
            for (auto id : tn.local_indices) nfps_indices.push_back(id);

            nfps_flat.push_back(hdr);
        }

        buildNfpBuckets();

        if (global_minX == INF) {
            global_minX = global_maxX = global_minY = global_maxY = 0.0;
        }
    }

    Point query(Point p) const {
        ld px = p.x, py = p.y;
        if (px < global_minX - GEPS || px > global_maxX + GEPS ||
            py < global_minY - GEPS || py > global_maxY + GEPS) {
            return {0.0, 0.0};
        }

        int inside_nfp = -1;
        if (!isInsideGlobal(px, py, inside_nfp)) return {0.0, 0.0};

        ld bestD2 = INF, bestPx = px, bestPy = py;

        const ld* __restrict ax_arr = g_ax.data();
        const ld* __restrict ay_arr = g_ay.data();
        const ld* __restrict abx_arr = g_abx.data();
        const ld* __restrict aby_arr = g_aby.data();
        const ld* __restrict abx_inv_arr = g_abx_inv.data();
        const ld* __restrict aby_inv_arr = g_aby_inv.data();

        const NFPHeader& hdr = nfps_flat[inside_nfp];
        const int* __restrict local_idx_ptr = &nfps_indices[hdr.idx_start];
        for (int i = 0; i < hdr.idx_count; ++i) {
            int idx = local_idx_ptr[i];
            processGeomIndex(idx, px, py, ax_arr, ay_arr, abx_arr, aby_arr, abx_inv_arr, aby_inv_arr,
                             bestD2, bestPx, bestPy);
        }

        int sz = (int)edgeMinX.size();
        if (sz == 0) return {0.0, 0.0};

        if (__builtin_expect(bestD2 > INF / 2, 0)) {
            int center_idx = 0, l = 0, r = sz - 1;
            while (l <= r) {
                int mid = l + ((r - l) >> 1);
                if (edgeMinX[mid] >= px) {
                    center_idx = mid;
                    r = mid - 1;
                } else {
                    l = mid + 1;
                }
            }
            int offsets[5] = {0, -1, 1, -2, 2};
            for (int k = 0; k < 5; ++k) {
                int idx = center_idx + offsets[k];
                if ((unsigned)idx < (unsigned)sz) {
                    processGeomIndex(idx, px, py, ax_arr, ay_arr, abx_arr, aby_arr, abx_inv_arr, aby_inv_arr,
                                     bestD2, bestPx, bestPy);
                }
            }
        }

        ld bestD = (bestD2 < INF / 2) ? sqrt(bestD2) : INF;

        // 【安全边界】：继续保持纯双精度，抹除转换损耗
        ld f_bound_r = px + bestD + 1e-4;
        ld f_bound_l = px - bestD - 1e-4;
        ld f_bound_t = py + bestD + 1e-4;
        ld f_bound_b = py - bestD - 1e-4;
        ld search_start = px - bestD - max_span_x - 1e-4;

        int l = 0, r = sz - 1, start_idx = sz;
        while (l <= r) {
            int mid = l + ((r - l) >> 1);
            if (edgeMinX[mid] >= search_start) {
                start_idx = mid;
                r = mid - 1;
            } else {
                l = mid + 1;
            }
        }

        for (int i = start_idx; i < sz; ++i) {
            if (edgeMinX[i] > f_bound_r) break;
            if (edgeMaxX[i] < f_bound_l || edgeMinY[i] > f_bound_t || edgeMaxY[i] < f_bound_b) continue;

            ld old_best = bestD2;
            processGeomIndex(i, px, py, ax_arr, ay_arr, abx_arr, aby_arr, abx_inv_arr, aby_inv_arr,
                             bestD2, bestPx, bestPy);

            if (__builtin_expect(bestD2 < old_best, 0)) {
                bestD = sqrt(bestD2);
                f_bound_r = px + bestD + 1e-4;
                f_bound_l = px - bestD - 1e-4;
                f_bound_t = py + bestD + 1e-4;
                f_bound_b = py - bestD - 1e-4;
            }
        }

        if (bestD2 < INF / 2) return {bestPx - px, bestPy - py};
        return {0.0, 0.0};
    }
};

int main() {
    // 换回原汁原味的、绝不会出格式偏差的 scanf
    int n1, n2;
    if (scanf("%d %d", &n1, &n2) != 2) return 0;
    if (n1 <= 0 || n2 <= 0) return 1;

    vector<Point> A(n1), B(n2);
    for (int i = 0; i < n1; ++i) {
        if (scanf("%lf %lf", &A[i].x, &A[i].y) != 2) return 0;
    }
    for (int i = 0; i < n2; ++i) {
        if (scanf("%lf %lf", &B[i].x, &B[i].y) != 2) return 0;
    }

    char okResp[16];
    if (scanf("%15s", okResp) != 1) return 0;
    if (strcmp(okResp, "OK") != 0) return 0;

    MTVSolver solver(A, B);

    printf("OK\n");
    fflush(stdout); // 必须在这一步释放给判题器！

    int m;
    if (scanf("%d", &m) != 1) return 0;
    if (m <= 0) return 0;

    vector<Point> testCases(m);
    for (int i = 0; i < m; ++i) {
        if (scanf("%lf %lf", &testCases[i].x, &testCases[i].y) != 2) return 0;
    }

    if (scanf("%15s", okResp) != 1) return 0;
    if (strcmp(okResp, "OK") != 0) return 0;

    // 输出标准的 M 及测试点答案
    printf("%d\n", m);
    for (int i = 0; i < m; ++i) {
        Point ans = solver.query(testCases[i]);
        if (fabs(ans.x) < 1e-7) ans.x = 0;
        if (fabs(ans.y) < 1e-7) ans.y = 0;
        printf("%.5f %.5f\n", ans.x, ans.y);
    }

    printf("OK\n");
    fflush(stdout);
    return 0;
}