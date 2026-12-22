/*
 * dag_trace.c - Raster Boundary & Gap-Bridging Tracer for AutoCAD 2007 DAGAREA
 *
 * Compiles with zero external libraries (loads gdiplus.dll dynamically):
 *   MinGW / GCC:  gcc -O2 -Wall dag_trace.c -o dag_trace.exe -lm
 *   MSVC:         cl /O2 dag_trace.c
 *   TinyCC:       tcc dag_trace.c -o dag_trace.exe
 */

#define _CRT_SECURE_NO_WARNINGS
#include <windows.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

/* ---------------- Dynamic GDI+ Definitions ---------------- */
typedef int GpStatus;
typedef void GpImage;
typedef void GpBitmap;

typedef struct {
    UINT32 GdiplusVersion;
    void *DebugEventCallback;
    BOOL SuppressBackgroundThread;
    BOOL SuppressExternalCodecs;
} GdiplusStartupInput;

typedef struct {
    INT X, Y, Width, Height;
} GpRect;

typedef struct {
    UINT Width;
    UINT Height;
    INT Stride;
    INT PixelFormat;
    void *Scan0;
    UINT_PTR Reserved;
} GpBitmapData;

#define PixelFormat32bppARGB 0x26200A
#define ImageLockModeRead    0x0001

typedef GpStatus (WINAPI *PFN_GdiplusStartup)(ULONG_PTR*, const GdiplusStartupInput*, void*);
typedef void     (WINAPI *PFN_GdiplusShutdown)(ULONG_PTR);
typedef GpStatus (WINAPI *PFN_GdipCreateBitmapFromFile)(const WCHAR*, GpBitmap**);
typedef GpStatus (WINAPI *PFN_GdipGetImageWidth)(GpImage*, UINT*);
typedef GpStatus (WINAPI *PFN_GdipGetImageHeight)(GpImage*, UINT*);
typedef GpStatus (WINAPI *PFN_GdipBitmapLockBits)(GpBitmap*, const GpRect*, UINT, INT, GpBitmapData*);
typedef GpStatus (WINAPI *PFN_GdipBitmapUnlockBits)(GpBitmap*, GpBitmapData*);
typedef GpStatus (WINAPI *PFN_GdipDisposeImage)(GpImage*);

/* ---------------- Data Structures ---------------- */
typedef struct {
    double x, y;
} PtD;

typedef struct {
    int x, y;
} PtI;

typedef struct {
    int x, y;
    int comp;
    double dx, dy; /* outward tangent */
} Endpoint;

typedef struct {
    int n_pts;
    int cap_pts;
    PtI *pts;
    int keep;
} BridgeLine;

typedef struct {
    int *pixel_count;
    int *minx, *maxx, *miny, *maxy;
    int count;
} CompStats;

/* ---------------- Utility Helpers ---------------- */
static void write_error(const char *out_path, const char *msg) {
    char tmp_path[MAX_PATH];
    FILE *f;
    snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", out_path);
    f = fopen(tmp_path, "w");
    if (!f) f = fopen(out_path, "w");
    if (f) {
        fprintf(f, "ERR %s\n", msg);
        fclose(f);
        if (strcmp(tmp_path, out_path) != 0) {
            MoveFileExA(tmp_path, out_path, MOVEFILE_REPLACE_EXISTING);
        }
    }
}

static inline uint8_t get_bit(const uint8_t *packed, size_t stride_bytes, int x, int y) {
    return (packed[(size_t)y * stride_bytes + (x >> 3)] >> (x & 7)) & 1;
}

static inline void set_bit(uint8_t *packed, size_t stride_bytes, int x, int y) {
    packed[(size_t)y * stride_bytes + (x >> 3)] |= (uint8_t)(1 << (x & 7));
}

/* ---------------- Exact 2-Pass Euclidean Distance Transform ---------------- */
static void edt_1d(const double *f, double *d, int n, int *v, double *z) {
    int k = 0;
    int q;
    int first = -1;
    for (q = 0; q < n; q++) {
        if (f[q] < 1e15) {
            first = q;
            break;
        }
    }
    if (first < 0) {
        for (q = 0; q < n; q++) d[q] = 1e18;
        return;
    }

    v[0] = first;
    z[0] = -1e18;
    z[1] = 1e18;

    for (q = first + 1; q < n; q++) {
        double s;
        if (f[q] >= 1e15) continue;
        for (;;) {
            int vk = v[k];
            s = ((f[q] + (double)q * q) - (f[vk] + (double)vk * vk)) / (2.0 * (q - vk));
            if (s <= z[k]) {
                k--;
                if (k < 0) { k = 0; break; }
            } else {
                break;
            }
        }
        k++;
        v[k] = q;
        z[k] = s;
        z[k + 1] = 1e18;
    }

    k = 0;
    for (q = 0; q < n; q++) {
        while (z[k + 1] < (double)q) k++;
        {
            double diff = (double)q - (double)v[k];
            d[q] = diff * diff + f[v[k]];
        }
    }
}

/* Computes squared Euclidean distance to pixels where mask[i] == target_val */
static int compute_edt2(const uint8_t *mask, int w, int h, uint8_t target_val, double *dist2) {
    int max_dim = (w > h) ? w : h;
    double *f = (double*)malloc((size_t)max_dim * sizeof(double));
    double *d = (double*)malloc((size_t)max_dim * sizeof(double));
    double *z = (double*)malloc((size_t)(max_dim + 2) * sizeof(double));
    int *v = (int*)malloc((size_t)max_dim * sizeof(int));
    int x, y;
    if (!f || !d || !z || !v) {
        free(f); free(d); free(z); free(v);
        return 0;
    }

    /* Pass 1: columns */
    for (x = 0; x < w; x++) {
        for (y = 0; y < h; y++) {
            f[y] = (mask[(size_t)y * w + x] == target_val) ? 0.0 : 1e18;
        }
        edt_1d(f, d, h, v, z);
        for (y = 0; y < h; y++) {
            dist2[(size_t)y * w + x] = d[y];
        }
    }

    /* Pass 2: rows */
    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            f[x] = dist2[(size_t)y * w + x];
        }
        edt_1d(f, d, w, v, z);
        for (x = 0; x < w; x++) {
            dist2[(size_t)y * w + x] = d[x];
        }
    }

    free(f); free(d); free(z); free(v);
    return 1;
}

/* Morphological closing using exact EDT (Fallback for blunt/non-endpoint gaps) */
static int morph_close_edt(const uint8_t *src, uint8_t *dst, int w, int h, double radius) {
    size_t n = (size_t)w * h;
    double *dist2 = (double*)malloc(n * sizeof(double));
    uint8_t *dilated = (uint8_t*)malloc(n);
    double r2 = radius * radius;
    size_t i;
    if (!dist2 || !dilated) {
        free(dist2); free(dilated);
        return 0;
    }
    if (!compute_edt2(src, w, h, 1, dist2)) {
        free(dist2); free(dilated);
        return 0;
    }
    for (i = 0; i < n; i++) {
        dilated[i] = (dist2[i] <= r2) ? 1 : 0;
    }
    if (!compute_edt2(dilated, w, h, 0, dist2)) {
        free(dist2); free(dilated);
        return 0;
    }
    for (i = 0; i < n; i++) {
        dst[i] = (dist2[i] > r2) ? 1 : src[i];
    }
    free(dist2);
    free(dilated);
    return 1;
}

/* ---------------- Zhang-Suen Thinning ---------------- */
static int zhang_suen_thin(const uint8_t *src, uint8_t *S, int w, int h) {
    size_t n = (size_t)w * h;
    uint8_t *del = (uint8_t*)malloc(n);
    int changed = 1;
    int x, y;
    if (!del) return 0;

    memcpy(S, src, n);
    /* Clear 1-px outer border to keep neighbor checks safe */
    for (x = 0; x < w; x++) { S[x] = 0; S[(size_t)(h - 1) * w + x] = 0; }
    for (y = 0; y < h; y++) { S[(size_t)y * w] = 0; S[(size_t)y * w + (w - 1)] = 0; }

    while (changed) {
        int iter;
        changed = 0;
        for (iter = 0; iter < 2; iter++) {
            int any_del = 0;
            memset(del, 0, n);
            for (y = 1; y < h - 1; y++) {
                size_t row = (size_t)y * w;
                for (x = 1; x < w - 1; x++) {
                    if (!S[row + x]) continue;
                    int p2 = S[row - w + x];
                    int p3 = S[row - w + x + 1];
                    int p4 = S[row + x + 1];
                    int p5 = S[row + w + x + 1];
                    int p6 = S[row + w + x];
                    int p7 = S[row + w + x - 1];
                    int p8 = S[row + x - 1];
                    int p9 = S[row - w + x - 1];
                    int B = p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9;
                    int A;
                    if (B < 2 || B > 6) continue;
                    A = (!p2 && p3) + (!p3 && p4) + (!p4 && p5) + (!p5 && p6) +
                        (!p6 && p7) + (!p7 && p8) + (!p8 && p9) + (!p9 && p2);
                    if (A != 1) continue;
                    if (iter == 0) {
                        if ((p2 * p4 * p6 == 0) && (p4 * p6 * p8 == 0)) {
                            del[row + x] = 1;
                            any_del = 1;
                        }
                    } else {
                        if ((p2 * p4 * p8 == 0) && (p2 * p6 * p8 == 0)) {
                            del[row + x] = 1;
                            any_del = 1;
                        }
                    }
                }
            }
            if (any_del) {
                size_t i;
                for (i = 0; i < n; i++) {
                    if (del[i]) S[i] = 0;
                }
                changed = 1;
            }
        }
    }

    free(del);
    return 1;
}

/* ---------------- 8-Connected Component Labeling on B ---------------- */
static int label_components(const uint8_t *B, int w, int h, int *comp_id, CompStats *stats) {
    size_t n = (size_t)w * h;
    int *stack = (int*)malloc(n * sizeof(int));
    int cap = 1024;
    int cid = 0;
    int x, y;
    const int dx8[8] = { -1, 0, 1, -1, 1, -1, 0, 1 };
    const int dy8[8] = { -1, -1, -1, 0, 0, 1, 1, 1 };

    if (!stack) return 0;
    memset(comp_id, 0, n * sizeof(int));
    stats->pixel_count = (int*)calloc(cap, sizeof(int));
    stats->minx = (int*)malloc(cap * sizeof(int));
    stats->maxx = (int*)malloc(cap * sizeof(int));
    stats->miny = (int*)malloc(cap * sizeof(int));
    stats->maxy = (int*)malloc(cap * sizeof(int));
    if (!stats->pixel_count || !stats->minx || !stats->maxx || !stats->miny || !stats->maxy) {
        free(stack);
        return 0;
    }

    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            size_t idx = (size_t)y * w + x;
            if (B[idx] == 1 && comp_id[idx] == 0) {
                int sp = 0;
                cid++;
                if (cid >= cap) {
                    cap *= 2;
                    stats->pixel_count = (int*)realloc(stats->pixel_count, cap * sizeof(int));
                    stats->minx = (int*)realloc(stats->minx, cap * sizeof(int));
                    stats->maxx = (int*)realloc(stats->maxx, cap * sizeof(int));
                    stats->miny = (int*)realloc(stats->miny, cap * sizeof(int));
                    stats->maxy = (int*)realloc(stats->maxy, cap * sizeof(int));
                }
                stats->pixel_count[cid] = 0;
                stats->minx[cid] = stats->maxx[cid] = x;
                stats->miny[cid] = stats->maxy[cid] = y;
                comp_id[idx] = cid;
                stack[sp++] = (int)idx;

                while (sp > 0) {
                    int cur = stack[--sp];
                    int cy = cur / w;
                    int cx = cur % w;
                    int k;
                    stats->pixel_count[cid]++;
                    if (cx < stats->minx[cid]) stats->minx[cid] = cx;
                    if (cx > stats->maxx[cid]) stats->maxx[cid] = cx;
                    if (cy < stats->miny[cid]) stats->miny[cid] = cy;
                    if (cy > stats->maxy[cid]) stats->maxy[cid] = cy;

                    for (k = 0; k < 8; k++) {
                        int nx = cx + dx8[k];
                        int ny = cy + dy8[k];
                        if (nx >= 0 && nx < w && ny >= 0 && ny < h) {
                            size_t nidx = (size_t)ny * w + nx;
                            if (B[nidx] == 1 && comp_id[nidx] == 0) {
                                comp_id[nidx] = cid;
                                stack[sp++] = (int)nidx;
                            }
                        }
                    }
                }
            }
        }
    }

    stats->count = cid;
    free(stack);
    return 1;
}

static void free_comp_stats(CompStats *stats) {
    free(stats->pixel_count);
    free(stats->minx);
    free(stats->maxx);
    free(stats->miny);
    free(stats->maxy);
}

static int is_small_text_comp(const CompStats *stats, int cid) {
    int bw, bh;
    if (cid <= 0 || cid > stats->count) return 1;
    bw = stats->maxx[cid] - stats->minx[cid] + 1;
    bh = stats->maxy[cid] - stats->miny[cid] + 1;
    return (stats->pixel_count[cid] <= 260 && bw <= 32 && bh <= 32);
}

/* ---------------- Skeleton Endpoint & Tangent Extraction ---------------- */
static void compute_skel_tangent(const uint8_t *S, int w, int h, int ex, int ey, double *odx, double *ody) {
    int cx = ex, cy = ey;
    int px = -1, py = -1;
    int step;
    const int dx8[8] = { -1, 0, 1, -1, 1, -1, 0, 1 };
    const int dy8[8] = { -1, -1, -1, 0, 0, 1, 1, 1 };

    for (step = 0; step < 6; step++) {
        int ncnt = 0, nx_best = -1, ny_best = -1, k;
        for (k = 0; k < 8; k++) {
            int nx = cx + dx8[k], ny = cy + dy8[k];
            if (nx >= 0 && nx < w && ny >= 0 && ny < h && S[(size_t)ny * w + nx]) {
                if (nx == px && ny == py) continue;
                ncnt++;
                nx_best = nx;
                ny_best = ny;
            }
        }
        if (ncnt == 0) break;
        if (ncnt > 1 && step > 0) break; /* stop at branch */
        px = cx; py = cy;
        cx = nx_best; cy = ny_best;
    }

    {
        double vx = (double)(ex - cx);
        double vy = (double)(ey - cy);
        double len = sqrt(vx * vx + vy * vy);
        if (len > 1e-6) {
            *odx = vx / len;
            *ody = vy / len;
        } else {
            *odx = 0.0;
            *ody = 0.0;
        }
    }
}

/* Supercover 4-connected line: count white span in B or record points */
static int trace_supercover_line(const uint8_t *B, int w, int h,
                                 int x0, int y0, int x1, int y1,
                                 int *out_white_span, BridgeLine *bl) {
    int dx = abs(x1 - x0), dy = abs(y1 - y0);
    int sx = (x0 < x1) ? 1 : -1;
    int sy = (y0 < y1) ? 1 : -1;
    int x = x0, y = y0;
    int err = dx - dy;
    int white_cnt = 0;

    if (bl) {
        bl->n_pts = 0;
        bl->cap_pts = (dx + dy + 8) * 2;
        bl->pts = (PtI*)malloc((size_t)bl->cap_pts * sizeof(PtI));
        bl->keep = 0;
        if (!bl->pts) return 0;
    }

    for (;;) {
        if (x >= 0 && x < w && y >= 0 && y < h) {
            if (B[(size_t)y * w + x] == 0) white_cnt++;
            if (bl && bl->n_pts < bl->cap_pts) {
                bl->pts[bl->n_pts].x = x;
                bl->pts[bl->n_pts].y = y;
                bl->n_pts++;
            }
        }
        if (x == x1 && y == y1) break;
        {
            int e2 = 2 * err;
            int step_x = (e2 > -dy);
            int step_y = (e2 < dx);
            if (step_x && step_y) {
                /* Supercover corner pixel to guarantee 4-connectivity */
                int cx = x + sx, cy = y;
                if (cx >= 0 && cx < w && cy >= 0 && cy < h) {
                    if (B[(size_t)cy * w + cx] == 0) white_cnt++;
                    if (bl && bl->n_pts < bl->cap_pts) {
                        bl->pts[bl->n_pts].x = cx;
                        bl->pts[bl->n_pts].y = cy;
                        bl->n_pts++;
                    }
                }
            }
            if (step_x) { err -= dy; x += sx; }
            if (step_y) { err += dx; y += sy; }
        }
    }
    if (out_white_span) *out_white_span = white_cnt;
    return 1;
}

/* Check if (x1,y1) and (x2,y2) are connected within max_steps along skeleton S */
static int skel_geodesic_close(const uint8_t *S, int w, int h, int x1, int y1, int x2, int y2, int max_steps) {
    /* Bounded BFS inside local window around midpoint */
    int r = max_steps + 2;
    int minx = (x1 < x2 ? x1 : x2) - r; if (minx < 0) minx = 0;
    int miny = (y1 < y2 ? y1 : y2) - r; if (miny < 0) miny = 0;
    int maxx = (x1 > x2 ? x1 : x2) + r; if (maxx >= w) maxx = w - 1;
    int maxy = (y1 > y2 ? y1 : y2) + r; if (maxy >= h) maxy = h - 1;
    int lw = maxx - minx + 1;
    int lh = maxy - miny + 1;
    uint8_t *vis = (uint8_t*)calloc((size_t)lw * lh, 1);
    int *qx = (int*)malloc((size_t)lw * lh * sizeof(int));
    int *qy = (int*)malloc((size_t)lw * lh * sizeof(int));
    int *qd = (int*)malloc((size_t)lw * lh * sizeof(int));
    int head = 0, tail = 0, found = 0;
    const int dx8[8] = { -1, 0, 1, -1, 1, -1, 0, 1 };
    const int dy8[8] = { -1, -1, -1, 0, 0, 1, 1, 1 };

    if (!vis || !qx || !qy || !qd) {
        free(vis); free(qx); free(qy); free(qd);
        return 0;
    }

    vis[(size_t)(y1 - miny) * lw + (x1 - minx)] = 1;
    qx[tail] = x1; qy[tail] = y1; qd[tail] = 0; tail++;

    while (head < tail) {
        int cx = qx[head], cy = qy[head], cd = qd[head];
        int k;
        head++;
        if (cx == x2 && cy == y2) { found = 1; break; }
        if (cd >= max_steps) continue;
        for (k = 0; k < 8; k++) {
            int nx = cx + dx8[k], ny = cy + dy8[k];
            if (nx >= minx && nx <= maxx && ny >= miny && ny <= maxy && S[(size_t)ny * w + nx]) {
                size_t lidx = (size_t)(ny - miny) * lw + (nx - minx);
                if (!vis[lidx]) {
                    vis[lidx] = 1;
                    qx[tail] = nx; qy[tail] = ny; qd[tail] = cd + 1; tail++;
                }
            }
        }
    }

    free(vis); free(qx); free(qy); free(qd);
    return found;
}

static int find_candidate_bridges(const uint8_t *B, const uint8_t *S, const int *comp_id,
                                  const CompStats *stats, int w, int h, int max_gap,
                                  BridgeLine **out_bridges, int *out_count) {
    int max_ep = 4096, n_ep = 0;
    Endpoint *eps = (Endpoint*)malloc((size_t)max_ep * sizeof(Endpoint));
    int x, y;
    int search_r = max_gap + 12;
    int geo_limit = (int)(2.5 * max_gap) + 12;
    BridgeLine *bridges = NULL;
    int n_br = 0, cap_br = 0;
    int i, j;

    if (!eps) return 0;

    /* Detect skeleton endpoints (A == 1 && B <= 2) */
    for (y = 1; y < h - 1; y++) {
        size_t row = (size_t)y * w;
        for (x = 1; x < w - 1; x++) {
            if (!S[row + x]) continue;
            int p2 = S[row - w + x], p3 = S[row - w + x + 1];
            int p4 = S[row + x + 1], p5 = S[row + w + x + 1];
            int p6 = S[row + w + x], p7 = S[row + w + x - 1];
            int p8 = S[row + x - 1], p9 = S[row - w + x - 1];
            int bsum = p2 + p3 + p4 + p5 + p6 + p7 + p8 + p9;
            int asum = (!p2 && p3) + (!p3 && p4) + (!p4 && p5) + (!p5 && p6) +
                       (!p6 && p7) + (!p7 && p8) + (!p8 && p9) + (!p9 && p2);
            if ((bsum == 1) || (bsum == 2 && asum == 1)) {
                int cid = comp_id[row + x];
                int duplicate = 0;
                if (cid > 0 && stats->pixel_count[cid] <= 4) continue; /* ignore tiny dust */
                /* Deduplicate 2-px adjacent endpoint pairs */
                for (i = n_ep - 1; i >= 0 && eps[i].y >= y - 2; i--) {
                    if (abs(eps[i].x - x) <= 1 && abs(eps[i].y - y) <= 1) {
                        duplicate = 1;
                        break;
                    }
                }
                if (duplicate) continue;
                if (n_ep >= max_ep) {
                    max_ep *= 2;
                    eps = (Endpoint*)realloc(eps, (size_t)max_ep * sizeof(Endpoint));
                    if (!eps) return 0;
                }
                eps[n_ep].x = x;
                eps[n_ep].y = y;
                eps[n_ep].comp = cid;
                compute_skel_tangent(S, w, h, x, y, &eps[n_ep].dx, &eps[n_ep].dy);
                n_ep++;
            }
        }
    }

    cap_br = (n_ep > 16) ? n_ep : 16;
    bridges = (BridgeLine*)malloc((size_t)cap_br * sizeof(BridgeLine));
    if (!bridges) { free(eps); return 0; }

    for (i = 0; i < n_ep; i++) {
        Endpoint *e1 = &eps[i];
        int small1 = is_small_text_comp(stats, e1->comp);
        double best_score = 1e9;
        int best_tx = -1, best_ty = -1;

        /* 1. Match to other endpoints */
        for (j = 0; j < n_ep; j++) {
            Endpoint *e2;
            double vx, vy, vlen, dot1, dot2, score;
            int wspan = 0;
            if (i == j) continue;
            e2 = &eps[j];
            vx = (double)(e2->x - e1->x);
            vy = (double)(e2->y - e1->y);
            if (fabs(vx) > search_r || fabs(vy) > search_r) continue;
            vlen = sqrt(vx * vx + vy * vy);
            if (vlen < 1.0 || vlen > search_r) continue;

            if (small1 && is_small_text_comp(stats, e2->comp)) {
                /* Avoid chaining tiny text digits together unless strongly collinear */
                dot1 = (e1->dx * vx + e1->dy * vy) / vlen;
                dot2 = (-e2->dx * vx - e2->dy * vy) / vlen;
                if (dot1 < 0.85 || dot2 < 0.85) continue;
            }

            if (e1->comp == e2->comp) {
                if (skel_geodesic_close(S, w, h, e1->x, e1->y, e2->x, e2->y, geo_limit)) {
                    continue;
                }
            }

            dot1 = (e1->dx == 0.0 && e1->dy == 0.0) ? 1.0 : ((e1->dx * vx + e1->dy * vy) / vlen);
            dot2 = (e2->dx == 0.0 && e2->dy == 0.0) ? 1.0 : ((-e2->dx * vx - e2->dy * vy) / vlen);
            if (dot1 < 0.25) continue;

            trace_supercover_line(B, w, h, e1->x, e1->y, e2->x, e2->y, &wspan, NULL);
            if (wspan < 1 || wspan > max_gap) continue;
            if (dot2 < 0.25 && wspan > max_gap * 0.65) continue;

            score = (double)wspan + (1.0 - dot1) * 1.5;
            if (score < best_score) {
                best_score = score;
                best_tx = e2->x;
                best_ty = e2->y;
            }
        }

        /* 2. Match to T-junction wall (any skeleton pixel) */
        {
            int allow_wall = 1;
            if (small1) {
                int bw = stats->maxx[e1->comp] - stats->minx[e1->comp] + 1;
                int bh = stats->maxy[e1->comp] - stats->miny[e1->comp] + 1;
                int long_dim = (bw > bh) ? bw : bh;
                int short_dim = (bw < bh) ? bw : bh;
                /* Allow only elongated dash segments, not chunky digits */
                if (!(long_dim >= 16 && long_dim >= short_dim * 2)) allow_wall = 0;
            }
            if (allow_wall && (e1->dx != 0.0 || e1->dy != 0.0)) {
                int y0 = e1->y - search_r; if (y0 < 1) y0 = 1;
                int y1 = e1->y + search_r; if (y1 > h - 2) y1 = h - 2;
                int x0 = e1->x - search_r; if (x0 < 1) x0 = 1;
                int x1 = e1->x + search_r; if (x1 > w - 2) x1 = w - 2;
                int sy, sx;
                for (sy = y0; sy <= y1; sy++) {
                    for (sx = x0; sx <= x1; sx++) {
                        double vx, vy, vlen, dot1, score;
                        int wspan = 0;
                        if (!S[(size_t)sy * w + sx]) continue;
                        vx = (double)(sx - e1->x);
                        vy = (double)(sy - e1->y);
                        vlen = sqrt(vx * vx + vy * vy);
                        if (vlen < 1.5 || vlen > search_r) continue;
                        dot1 = (e1->dx * vx + e1->dy * vy) / vlen;
                        if (dot1 < 0.50) continue;
                        if (comp_id[(size_t)sy * w + sx] == e1->comp) {
                            if (skel_geodesic_close(S, w, h, e1->x, e1->y, sx, sy, geo_limit)) {
                                continue;
                            }
                        }
                        trace_supercover_line(B, w, h, e1->x, e1->y, sx, sy, &wspan, NULL);
                        if (wspan < 1 || wspan > max_gap) continue;
                        score = (double)wspan + 1.5 + (1.0 - dot1) * 2.0;
                        if (score < best_score) {
                            best_score = score;
                            best_tx = sx;
                            best_ty = sy;
                        }
                    }
                }
            }
        }

        if (best_tx >= 0) {
            if (n_br >= cap_br) {
                cap_br *= 2;
                bridges = (BridgeLine*)realloc(bridges, (size_t)cap_br * sizeof(BridgeLine));
                if (!bridges) { free(eps); return 0; }
            }
            trace_supercover_line(B, w, h, e1->x, e1->y, best_tx, best_ty, NULL, &bridges[n_br]);
            n_br++;
        }
    }

    free(eps);
    *out_bridges = bridges;
    *out_count = n_br;
    return 1;
}

static void free_bridges(BridgeLine *bridges, int n_br) {
    int i;
    for (i = 0; i < n_br; i++) free(bridges[i].pts);
    free(bridges);
}

/* ---------------- 4-Connected Flood Fill & Hole Fill ---------------- */
static int flood_fill_4(const uint8_t *barrier, uint8_t *mask, int w, int h,
                        int sx, int sy, int *touched_edge_flags) {
    size_t n = (size_t)w * h;
    int *qx = (int*)malloc(n * sizeof(int));
    int *qy = (int*)malloc(n * sizeof(int));
    int head = 0, tail = 0;
    int edge_flags = 0; /* bit 0:x=0, 1:x=w-1, 2:y=0, 3:y=h-1 */
    const int dx4[4] = { 1, -1, 0, 0 };
    const int dy4[4] = { 0, 0, 1, -1 };

    if (!qx || !qy) { free(qx); free(qy); return -1; }
    memset(mask, 0, n);
    if (barrier[(size_t)sy * w + sx] != 0) {
        free(qx); free(qy);
        return 0;
    }

    mask[(size_t)sy * w + sx] = 1;
    qx[tail] = sx; qy[tail] = sy; tail++;

    while (head < tail) {
        int cx = qx[head], cy = qy[head], k;
        head++;
        if (cx == 0) edge_flags |= 1;
        if (cx == w - 1) edge_flags |= 2;
        if (cy == 0) edge_flags |= 4;
        if (cy == h - 1) edge_flags |= 8;

        for (k = 0; k < 4; k++) {
            int nx = cx + dx4[k], ny = cy + dy4[k];
            if (nx >= 0 && nx < w && ny >= 0 && ny < h) {
                size_t nidx = (size_t)ny * w + nx;
                if (barrier[nidx] == 0 && mask[nidx] == 0) {
                    mask[nidx] = 1;
                    qx[tail] = nx; qy[tail] = ny; tail++;
                }
            }
        }
    }

    free(qx); free(qy);
    if (touched_edge_flags) *touched_edge_flags = edge_flags;
    return tail;
}

/* Fills all internal holes in mask (eliminates internal text/numbers/loops) */
static int fill_holes(uint8_t *mask, int w, int h) {
    int pw = w + 2, ph = h + 2;
    size_t pn = (size_t)pw * ph;
    uint8_t *ext = (uint8_t*)calloc(pn, 1);
    int *qx = (int*)malloc(pn * sizeof(int));
    int *qy = (int*)malloc(pn * sizeof(int));
    int head = 0, tail = 0, x, y;
    const int dx4[4] = { 1, -1, 0, 0 };
    const int dy4[4] = { 0, 0, 1, -1 };

    if (!ext || !qx || !qy) { free(ext); free(qx); free(qy); return 0; }

    ext[0] = 1;
    qx[tail] = 0; qy[tail] = 0; tail++;

    while (head < tail) {
        int cx = qx[head], cy = qy[head], k;
        head++;
        for (k = 0; k < 4; k++) {
            int nx = cx + dx4[k], ny = cy + dy4[k];
            if (nx >= 0 && nx < pw && ny >= 0 && ny < ph) {
                size_t pidx = (size_t)ny * pw + nx;
                if (!ext[pidx]) {
                    int mx = nx - 1, my = ny - 1;
                    int is_inside = (mx >= 0 && mx < w && my >= 0 && my < h && mask[(size_t)my * w + mx]);
                    if (!is_inside) {
                        ext[pidx] = 1;
                        qx[tail] = nx; qy[tail] = ny; tail++;
                    }
                }
            }
        }
    }

    for (y = 0; y < h; y++) {
        for (x = 0; x < w; x++) {
            if (!ext[(size_t)(y + 1) * pw + (x + 1)]) {
                mask[(size_t)y * w + x] = 1;
            }
        }
    }

    free(ext); free(qx); free(qy);
    return 1;
}

/* ---------------- Marching Squares Contour Extraction ---------------- */
static int extract_marching_squares(const uint8_t *W_plot, int w, int h,
                                    int minx, int miny, int maxx, int maxy,
                                    int roi_x0, int roi_y0,
                                    PtD **out_pts, int *out_n) {
    /* Find topmost, leftmost pixel in W_plot */
    int sx = -1, sy = -1, x, y;
    int cx, cy, in_edge, start_cx, start_cy, start_in;
    int cap = 4096, n = 0;
    PtD *pts = (PtD*)malloc((size_t)cap * sizeof(PtD));
    int max_steps = (maxx - minx + 4) * (maxy - miny + 4) * 4;
    int steps = 0;
    if (!pts) return 0;

    for (y = miny; y <= maxy && sy < 0; y++) {
        for (x = minx; x <= maxx; x++) {
            if (W_plot[(size_t)y * w + x]) {
                sx = x; sy = y;
                break;
            }
        }
    }
    if (sx < 0) { free(pts); return 0; }

    /* Cell (sx - 1, sy - 1) has BR=(sx,sy)=1, others=0 -> Case 2, enter Bottom (2) */
    start_cx = cx = sx - 1;
    start_cy = cy = sy - 1;
    start_in = in_edge = 2;

    for (;;) {
        int tl = (cx >= 0 && cx < w && cy >= 0 && cy < h) ? W_plot[(size_t)cy * w + cx] : 0;
        int tr = (cx + 1 >= 0 && cx + 1 < w && cy >= 0 && cy < h) ? W_plot[(size_t)cy * w + (cx + 1)] : 0;
        int br = (cx + 1 >= 0 && cx + 1 < w && cy + 1 >= 0 && cy + 1 < h) ? W_plot[(size_t)(cy + 1) * w + (cx + 1)] : 0;
        int bl = (cx >= 0 && cx < w && cy + 1 >= 0 && cy + 1 < h) ? W_plot[(size_t)(cy + 1) * w + cx] : 0;
        int code = (tl << 3) | (tr << 2) | (br << 1) | bl;
        int out_edge = -1;
        double px = 0.0, py = 0.0;

        switch (code) {
            case 1:  out_edge = 2; break;
            case 2:  out_edge = 1; break;
            case 3:  out_edge = 1; break;
            case 4:  out_edge = 0; break;
            case 5:  out_edge = (in_edge == 3) ? 2 : 0; break;
            case 6:  out_edge = 0; break;
            case 7:  out_edge = 0; break;
            case 8:  out_edge = 3; break;
            case 9:  out_edge = 2; break;
            case 10: out_edge = (in_edge == 0) ? 3 : 1; break;
            case 11: out_edge = 1; break;
            case 12: out_edge = 3; break;
            case 13: out_edge = 2; break;
            case 14: out_edge = 3; break;
            default: break;
        }
        if (out_edge < 0) break;

        if (out_edge == 0)      { px = (double)cx + 1.0; py = (double)cy + 0.5; }
        else if (out_edge == 1) { px = (double)cx + 1.5; py = (double)cy + 1.0; }
        else if (out_edge == 2) { px = (double)cx + 1.0; py = (double)cy + 1.5; }
        else                    { px = (double)cx + 0.5; py = (double)cy + 1.0; }

        if (n >= cap) {
            cap *= 2;
            pts = (PtD*)realloc(pts, (size_t)cap * sizeof(PtD));
            if (!pts) return 0;
        }
        pts[n].x = px + (double)roi_x0;
        pts[n].y = py + (double)roi_y0;
        n++;

        if (out_edge == 0)      { cy--; in_edge = 2; }
        else if (out_edge == 1) { cx++; in_edge = 3; }
        else if (out_edge == 2) { cy++; in_edge = 0; }
        else                    { cx--; in_edge = 1; }

        steps++;
        if (cx == start_cx && cy == start_cy && in_edge == start_in) break;
        if (steps >= max_steps) break;
    }

    *out_pts = pts;
    *out_n = n;
    return (n >= 3);
}

/* ---------------- Centerline Projection & Closed-Loop RDP ---------------- */
static void project_to_centerline(PtD *pts, int n, const uint8_t *B_final,
                                  int w, int h, int roi_x0, int roi_y0) {
    PtD *norm = (PtD*)malloc((size_t)n * sizeof(PtD));
    PtD *out  = (PtD*)malloc((size_t)n * sizeof(PtD));
    int hist[16];
    int i, total_samples = 0, med_thick = 2;
    double max_half;
    if (!norm || !out) { free(norm); free(out); return; }
    memset(hist, 0, sizeof(hist));

    for (i = 0; i < n; i++) {
        int ip = (i + 3) % n;
        int im = (i - 3 + n) % n;
        double dx = pts[ip].x - pts[im].x;
        double dy = pts[ip].y - pts[im].y;
        double len = sqrt(dx * dx + dy * dy);
        if (len > 1e-6) {
            /* Outward normal is (dy, -dx) */
            norm[i].x = dy / len;
            norm[i].y = -dx / len;
        } else {
            norm[i].x = 0.0;
            norm[i].y = 0.0;
        }
    }

    /* Estimate median black wall thickness */
    for (i = 0; i < n; i += 2) {
        double nx = norm[i].x, ny = norm[i].y;
        double px = pts[i].x - roi_x0, py = pts[i].y - roi_y0;
        int s, black_run = 0, started = 0;
        if (nx == 0.0 && ny == 0.0) continue;
        for (s = 0; s <= 14; s++) {
            int ix = (int)floor(px + nx * (0.3 + s * 0.85));
            int iy = (int)floor(py + ny * (0.3 + s * 0.85));
            if (ix < 0 || ix >= w || iy < 0 || iy >= h) break;
            if (B_final[(size_t)iy * w + ix] != 0) {
                started = 1;
                black_run++;
            } else if (started) {
                break;
            }
        }
        {
            int approx_t = (int)(black_run * 0.85 + 0.5);
            if (approx_t >= 1 && approx_t <= 12) {
                hist[approx_t]++;
                total_samples++;
            }
        }
    }
    if (total_samples > 0) {
        int cum = 0, t;
        for (t = 1; t <= 12; t++) {
            cum += hist[t];
            if (cum * 2 >= total_samples) {
                med_thick = t;
                break;
            }
        }
    }
    max_half = 0.5 * (double)med_thick;
    if (max_half < 0.5) max_half = 0.5;
    if (max_half > 6.0) max_half = 6.0;

    for (i = 0; i < n; i++) {
        double nx = norm[i].x, ny = norm[i].y;
        double px = pts[i].x - roi_x0, py = pts[i].y - roi_y0;
        int s, black_run = 0, started = 0;
        double offset = max_half;
        for (s = 0; s <= 14; s++) {
            int ix = (int)floor(px + nx * (0.3 + s * 0.85));
            int iy = (int)floor(py + ny * (0.3 + s * 0.85));
            if (ix < 0 || ix >= w || iy < 0 || iy >= h) break;
            if (B_final[(size_t)iy * w + ix] != 0) {
                started = 1;
                black_run++;
            } else if (started) {
                break;
            }
        }
        if (started) {
            double t = black_run * 0.85;
            if (t >= 1.0 && t <= 12.0) {
                offset = 0.5 * t;
                if (offset > max_half + 0.75) offset = max_half + 0.75;
            }
        }
        out[i].x = pts[i].x + nx * offset;
        out[i].y = pts[i].y + ny * offset;
    }

    /* Gentle 1-pass smoothing [0.2, 0.6, 0.2] to eliminate discrete thickness steps */
    for (i = 0; i < n; i++) {
        int im = (i - 1 + n) % n;
        int ip = (i + 1) % n;
        pts[i].x = 0.2 * out[im].x + 0.6 * out[i].x + 0.2 * out[ip].x;
        pts[i].y = 0.2 * out[im].y + 0.6 * out[i].y + 0.2 * out[ip].y;
    }

    free(norm);
    free(out);
}

static double perp_dist(PtD p, PtD a, PtD b) {
    double dx = b.x - a.x, dy = b.y - a.y;
    double len2 = dx * dx + dy * dy;
    if (len2 < 1e-12) {
        double ex = p.x - a.x, ey = p.y - a.y;
        return sqrt(ex * ex + ey * ey);
    }
    return fabs(dy * p.x - dx * p.y + b.x * a.y - b.y * a.x) / sqrt(len2);
}

static void rdp_open(const PtD *pts, int n, double eps, uint8_t *keep) {
    int *st_a = (int*)malloc((size_t)n * sizeof(int));
    int *st_b = (int*)malloc((size_t)n * sizeof(int));
    int sp = 0;
    if (!st_a || !st_b) { free(st_a); free(st_b); return; }

    keep[0] = 1;
    keep[n - 1] = 1;
    st_a[sp] = 0;
    st_b[sp] = n - 1;
    sp++;

    while (sp > 0) {
        int a = st_a[--sp];
        int b = st_b[sp];
        int i, idx = -1;
        double dmax = 0.0;
        for (i = a + 1; i < b; i++) {
            double d = perp_dist(pts[i], pts[a], pts[b]);
            if (d > dmax) {
                dmax = d;
                idx = i;
            }
        }
        if (dmax > eps && idx >= 0) {
            keep[idx] = 1;
            if (idx - a > 1) { st_a[sp] = a; st_b[sp] = idx; sp++; }
            if (b - idx > 1) { st_a[sp] = idx; st_b[sp] = b; sp++; }
        }
    }
    free(st_a);
    free(st_b);
}

static int simplify_closed_rdp(PtD **io_pts, int *io_n, double eps) {
    PtD *pts = *io_pts;
    int n = *io_n;
    double cx = 0.0, cy = 0.0, best_d = -1.0;
    int i, i0 = 0, i1 = 0;
    PtD *chain1 = NULL, *chain2 = NULL, *res = NULL;
    uint8_t *keep1 = NULL, *keep2 = NULL;
    int len1, len2, out_n = 0;

    if (n <= 4 || eps <= 0.0) return 1;

    for (i = 0; i < n; i++) { cx += pts[i].x; cy += pts[i].y; }
    cx /= n; cy /= n;
    for (i = 0; i < n; i++) {
        double d = (pts[i].x - cx) * (pts[i].x - cx) + (pts[i].y - cy) * (pts[i].y - cy);
        if (d > best_d) { best_d = d; i0 = i; }
    }
    best_d = -1.0;
    for (i = 0; i < n; i++) {
        double d = (pts[i].x - pts[i0].x) * (pts[i].x - pts[i0].x) + (pts[i].y - pts[i0].y) * (pts[i].y - pts[i0].y);
        if (d > best_d) { best_d = d; i1 = i; }
    }
    if (i0 == i1) return 1;

    len1 = (i1 - i0 + n) % n + 1;
    len2 = (i0 - i1 + n) % n + 1;
    chain1 = (PtD*)malloc((size_t)len1 * sizeof(PtD));
    chain2 = (PtD*)malloc((size_t)len2 * sizeof(PtD));
    keep1 = (uint8_t*)calloc((size_t)len1, 1);
    keep2 = (uint8_t*)calloc((size_t)len2, 1);
    res = (PtD*)malloc((size_t)n * sizeof(PtD));
    if (!chain1 || !chain2 || !keep1 || !keep2 || !res) {
        free(chain1); free(chain2); free(keep1); free(keep2); free(res);
        return 0;
    }

    for (i = 0; i < len1; i++) chain1[i] = pts[(i0 + i) % n];
    for (i = 0; i < len2; i++) chain2[i] = pts[(i1 + i) % n];

    rdp_open(chain1, len1, eps, keep1);
    rdp_open(chain2, len2, eps, keep2);

    for (i = 0; i < len1 - 1; i++) if (keep1[i]) res[out_n++] = chain1[i];
    for (i = 0; i < len2 - 1; i++) if (keep2[i]) res[out_n++] = chain2[i];

    free(chain1); free(chain2); free(keep1); free(keep2);
    if (out_n >= 3) {
        free(pts);
        *io_pts = res;
        *io_n = out_n;
    } else {
        free(res);
    }
    return 1;
}

/* ---------------- Main Tracing Pipeline on an ROI ---------------- */
static int solve_roi(const uint8_t *packed, size_t packed_stride, int img_w, int img_h,
                     int roi_x0, int roi_y0, int rw, int rh,
                     int seed_gx, int seed_gy, int max_gap, double min_area_px,
                     double simplify_eps, int centerline_mode,
                     int *need_expand, int *used_sx, int *used_sy,
                     double *out_cx, double *out_cy, double *out_area_px,
                     int *out_bridges_kept, PtD **out_pts, int *out_n, char *err_buf) {
    size_t n = (size_t)rw * rh;
    uint8_t *B = (uint8_t*)malloc(n);
    uint8_t *S = (uint8_t*)malloc(n);
    uint8_t *B_br = (uint8_t*)malloc(n);
    uint8_t *W_plot = (uint8_t*)malloc(n);
    int *comp_id = (int*)malloc(n * sizeof(int));
    CompStats stats;
    BridgeLine *bridges = NULL;
    int n_br = 0, kept_br = 0;
    int sx = seed_gx - roi_x0;
    int sy = seed_gy - roi_y0;
    int x, y, i, edge_flags = 0, flooded = 0;
    int is_full_img = (roi_x0 == 0 && roi_y0 == 0 && rw == img_w && rh == img_h);

    *need_expand = 0;
    if (!B || !S || !B_br || !W_plot || !comp_id) {
        free(B); free(S); free(B_br); free(W_plot); free(comp_id);
        strcpy(err_buf, "Out of memory allocating ROI buffers.");
        return 0;
    }

    for (y = 0; y < rh; y++) {
        for (x = 0; x < rw; x++) {
            B[(size_t)y * rw + x] = get_bit(packed, packed_stride, roi_x0 + x, roi_y0 + y);
        }
    }

    /* Seed snap within 6 px if user clicked on internal text or edge pixel */
    if (B[(size_t)sy * rw + sx] != 0) {
        int found = 0, r, dx, dy;
        for (r = 1; r <= 6 && !found; r++) {
            for (dy = -r; dy <= r && !found; dy++) {
                for (dx = -r; dx <= r && !found; dx++) {
                    int nx = sx + dx, ny = sy + dy;
                    if (nx >= 0 && nx < rw && ny >= 0 && ny < rh && B[(size_t)ny * rw + nx] == 0) {
                        sx = nx; sy = ny;
                        found = 1;
                    }
                }
            }
        }
        if (!found) {
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Clicked point is inside a solid black area. Click inside a white plot.");
            return 0;
        }
    }
    *used_sx = roi_x0 + sx;
    *used_sy = roi_y0 + sy;

    memcpy(B_br, B, n);
    if (max_gap > 0) {
        if (!label_components(B, rw, rh, comp_id, &stats)) {
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Failed connected-component labeling.");
            return 0;
        }
        if (!zhang_suen_thin(B, S, rw, rh)) {
            free_comp_stats(&stats);
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Failed skeleton thinning.");
            return 0;
        }
        if (!find_candidate_bridges(B, S, comp_id, &stats, rw, rh, max_gap, &bridges, &n_br)) {
            free_comp_stats(&stats);
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Failed gap-bridge analysis.");
            return 0;
        }
        for (i = 0; i < n_br; i++) {
            int p;
            for (p = 0; p < bridges[i].n_pts; p++) {
                int bx = bridges[i].pts[p].x, by = bridges[i].pts[p].y;
                if (B_br[(size_t)by * rw + bx] == 0) B_br[(size_t)by * rw + bx] = 2;
            }
        }
        free_comp_stats(&stats);
    }

    flooded = flood_fill_4(B_br, W_plot, rw, rh, sx, sy, &edge_flags);
    if (flooded <= 0) {
        free_bridges(bridges, n_br);
        free(B); free(S); free(B_br); free(W_plot); free(comp_id);
        strcpy(err_buf, "Flood fill failed at seed point.");
        return 0;
    }

    /* Check if flood touched an artificial ROI edge (not the true TIF border) */
    if (!is_full_img) {
        int hit_art = 0;
        if ((edge_flags & 1) && roi_x0 > 0) hit_art = 1;
        if ((edge_flags & 2) && roi_x0 + rw < img_w) hit_art = 1;
        if ((edge_flags & 4) && roi_y0 > 0) hit_art = 1;
        if ((edge_flags & 8) && roi_y0 + rh < img_h) hit_art = 1;
        if (hit_art) {
            *need_expand = 1;
            free_bridges(bridges, n_br);
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            return 0;
        }
    }

    /* Tier 2 fallback: if massive leak on full image, try EDT morphological closing */
    if (is_full_img && max_gap > 0 && (double)flooded > 0.65 * (double)img_w * (double)img_h) {
        uint8_t *B_closed = (uint8_t*)malloc(n);
        if (B_closed && morph_close_edt(B, B_closed, rw, rh, 0.5 * (double)max_gap + 0.5)) {
            int f2 = flood_fill_4(B_closed, W_plot, rw, rh, sx, sy, &edge_flags);
            if (f2 > 0 && (double)f2 < 0.65 * (double)img_w * (double)img_h) {
                memcpy(B_br, B_closed, n);
                flooded = f2;
                free_bridges(bridges, n_br);
                bridges = NULL;
                n_br = 0;
            }
        }
        free(B_closed);
    }

    if (is_full_img && (double)flooded > 0.70 * (double)img_w * (double)img_h) {
        free_bridges(bridges, n_br);
        free(B); free(S); free(B_br); free(W_plot); free(comp_id);
        strcpy(err_buf, "Boundary appears open or leaks across the map. Increase Max Gap or check plot boundary.");
        return 0;
    }

    /* Hole-fill removes internal Dag numbers / handwritten marks */
    fill_holes(W_plot, rw, rh);

    /* Load-bearing bridge filter: keep only bridges separating W_plot from exterior */
    if (n_br > 0) {
        const int dx4[4] = { 1, -1, 0, 0 };
        const int dy4[4] = { 0, 0, 1, -1 };
        for (i = 0; i < n_br; i++) {
            int p, touches_in = 0, touches_out = 0;
            for (p = 0; p < bridges[i].n_pts; p++) {
                int bx = bridges[i].pts[p].x, by = bridges[i].pts[p].y, k;
                for (k = 0; k < 4; k++) {
                    int nx = bx + dx4[k], ny = by + dy4[k];
                    if (nx >= 0 && nx < rw && ny >= 0 && ny < rh) {
                        size_t nidx = (size_t)ny * rw + nx;
                        if (W_plot[nidx] == 1) touches_in = 1;
                        else if (B_br[nidx] == 0) touches_out = 1;
                    }
                }
            }
            if (touches_in && touches_out) {
                bridges[i].keep = 1;
                kept_br++;
            }
        }

        /* Reconstruct B_br with only load-bearing bridges and re-flood cleanly */
        memcpy(B_br, B, n);
        for (i = 0; i < n_br; i++) {
            if (bridges[i].keep) {
                int p;
                for (p = 0; p < bridges[i].n_pts; p++) {
                    int bx = bridges[i].pts[p].x, by = bridges[i].pts[p].y;
                    if (B_br[(size_t)by * rw + bx] == 0) B_br[(size_t)by * rw + bx] = 2;
                }
            }
        }
        flood_fill_4(B_br, W_plot, rw, rh, sx, sy, &edge_flags);
        fill_holes(W_plot, rw, rh);
    }
    *out_bridges_kept = kept_br;

    /* Tight bounding box of W_plot */
    {
        int minx = rw, miny = rh, maxx = -1, maxy = -1;
        long long area_cnt = 0;
        for (y = 0; y < rh; y++) {
            for (x = 0; x < rw; x++) {
                if (W_plot[(size_t)y * rw + x]) {
                    area_cnt++;
                    if (x < minx) minx = x;
                    if (x > maxx) maxx = x;
                    if (y < miny) miny = y;
                    if (y > maxy) maxy = y;
                }
            }
        }

        if ((double)area_cnt < min_area_px) {
            free_bridges(bridges, n_br);
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Detected white region is smaller than minimum plot area.");
            return 0;
        }
        *out_area_px = (double)area_cnt;

        /* Pole of Inaccessibility via EDT inside tight box */
        {
            int pad = 1;
            int bx0 = (minx - pad >= 0) ? minx - pad : 0;
            int by0 = (miny - pad >= 0) ? miny - pad : 0;
            int bx1 = (maxx + pad < rw) ? maxx + pad : rw - 1;
            int by1 = (maxy + pad < rh) ? maxy + pad : rh - 1;
            int bw = bx1 - bx0 + 1;
            int bh = by1 - by0 + 1;
            uint8_t *sub = (uint8_t*)malloc((size_t)bw * bh);
            double *dt2 = (double*)malloc((size_t)bw * bh * sizeof(double));
            if (sub && dt2) {
                double best_d2 = -1.0;
                int best_cx = sx, best_cy = sy;
                for (y = 0; y < bh; y++) {
                    memcpy(sub + (size_t)y * bw, W_plot + (size_t)(by0 + y) * rw + bx0, (size_t)bw);
                }
                if (compute_edt2(sub, bw, bh, 0, dt2)) {
                    for (y = 0; y < bh; y++) {
                        for (x = 0; x < bw; x++) {
                            if (sub[(size_t)y * bw + x] && dt2[(size_t)y * bw + x] > best_d2) {
                                best_d2 = dt2[(size_t)y * bw + x];
                                best_cx = bx0 + x;
                                best_cy = by0 + y;
                            }
                        }
                    }
                }
                *out_cx = (double)roi_x0 + best_cx + 0.5;
                *out_cy = (double)roi_y0 + best_cy + 0.5;
            } else {
                *out_cx = (double)(roi_x0 + sx) + 0.5;
                *out_cy = (double)(roi_y0 + sy) + 0.5;
            }
            free(sub);
            free(dt2);
        }

        if (!extract_marching_squares(W_plot, rw, rh, minx, miny, maxx, maxy,
                                      roi_x0, roi_y0, out_pts, out_n)) {
            free_bridges(bridges, n_br);
            free(B); free(S); free(B_br); free(W_plot); free(comp_id);
            strcpy(err_buf, "Failed to extract closed contour.");
            return 0;
        }
    }

    if (centerline_mode) {
        project_to_centerline(*out_pts, *out_n, B_br, rw, rh, roi_x0, roi_y0);
    }
    if (simplify_eps > 0.0) {
        simplify_closed_rdp(out_pts, out_n, simplify_eps);
    }

    free_bridges(bridges, n_br);
    free(B); free(S); free(B_br); free(W_plot); free(comp_id);
    return 1;
}

/* ---------------- Program Entry Point ---------------- */
int main(int argc, char **argv) {
    char img_path[1024] = {0};
    int seed_x = 0, seed_y = 0, max_gap = 12, threshold = 128, centerline_mode = 1;
    double min_area_px = 25.0, simplify_eps = 1.0;
    const char *job_path, *out_path;
    FILE *jf;

    HMODULE hGdip = NULL;
    PFN_GdiplusStartup pStartup;
    PFN_GdiplusShutdown pShutdown;
    PFN_GdipCreateBitmapFromFile pCreateFromFile;
    PFN_GdipGetImageWidth pGetW;
    PFN_GdipGetImageHeight pGetH;
    PFN_GdipBitmapLockBits pLockBits;
    PFN_GdipBitmapUnlockBits pUnlockBits;
    PFN_GdipDisposeImage pDispose;
    ULONG_PTR gdip_token = 0;
    GdiplusStartupInput gdip_in = { 1, NULL, FALSE, FALSE };
    WCHAR wimg_path[1024];
    GpBitmap *bmp = NULL;
    UINT img_w = 0, img_h = 0;
    size_t packed_stride;
    uint8_t *packed = NULL;

    if (argc < 3) {
        fprintf(stderr, "Usage: dag_trace.exe <job_file> <out_file>\n");
        return 1;
    }
    job_path = argv[1];
    out_path = argv[2];

    jf = fopen(job_path, "r");
    if (!jf) {
        write_error(out_path, "Cannot open job parameter file.");
        return 1;
    }
    if (!fgets(img_path, sizeof(img_path), jf)) {
        fclose(jf);
        write_error(out_path, "Job file missing image path.");
        return 1;
    }
    {
        size_t len = strlen(img_path);
        while (len > 0 && (img_path[len - 1] == '\n' || img_path[len - 1] == '\r')) {
            img_path[--len] = '\0';
        }
    }
    fscanf(jf, "%d %d", &seed_x, &seed_y);
    fscanf(jf, "%d", &max_gap);
    fscanf(jf, "%d", &threshold);
    fscanf(jf, "%lf", &min_area_px);
    fscanf(jf, "%lf", &simplify_eps);
    fscanf(jf, "%d", &centerline_mode);
    fclose(jf);

    if (threshold < 1) threshold = 1;
    if (threshold > 254) threshold = 254;
    if (max_gap < 0) max_gap = 0;

    hGdip = LoadLibraryA("gdiplus.dll");
    if (!hGdip) {
        write_error(out_path, "Windows gdiplus.dll could not be loaded.");
        return 1;
    }
    pStartup        = (PFN_GdiplusStartup)GetProcAddress(hGdip, "GdiplusStartup");
    pShutdown       = (PFN_GdiplusShutdown)GetProcAddress(hGdip, "GdiplusShutdown");
    pCreateFromFile = (PFN_GdipCreateBitmapFromFile)GetProcAddress(hGdip, "GdipCreateBitmapFromFile");
    pGetW           = (PFN_GdipGetImageWidth)GetProcAddress(hGdip, "GdipGetImageWidth");
    pGetH           = (PFN_GdipGetImageHeight)GetProcAddress(hGdip, "GdipGetImageHeight");
    pLockBits       = (PFN_GdipBitmapLockBits)GetProcAddress(hGdip, "GdipBitmapLockBits");
    pUnlockBits     = (PFN_GdipBitmapUnlockBits)GetProcAddress(hGdip, "GdipBitmapUnlockBits");
    pDispose        = (PFN_GdipDisposeImage)GetProcAddress(hGdip, "GdipDisposeImage");

    if (!pStartup || !pShutdown || !pCreateFromFile || !pGetW || !pGetH ||
        !pLockBits || !pUnlockBits || !pDispose) {
        FreeLibrary(hGdip);
        write_error(out_path, "Missing required GDI+ entry points.");
        return 1;
    }
    if (pStartup(&gdip_token, &gdip_in, NULL) != 0) {
        FreeLibrary(hGdip);
        write_error(out_path, "GdiplusStartup failed.");
        return 1;
    }

    MultiByteToWideChar(CP_ACP, 0, img_path, -1, wimg_path, 1024);
    if (pCreateFromFile(wimg_path, &bmp) != 0 || !bmp) {
        pShutdown(gdip_token);
        FreeLibrary(hGdip);
        write_error(out_path, "Failed to open TIF image file via GDI+.");
        return 1;
    }
    pGetW(bmp, &img_w);
    pGetH(bmp, &img_h);
    if (img_w == 0 || img_h == 0) {
        pDispose(bmp);
        pShutdown(gdip_token);
        FreeLibrary(hGdip);
        write_error(out_path, "Invalid TIF dimensions.");
        return 1;
    }
    if (seed_x < 0 || seed_x >= (int)img_w || seed_y < 0 || seed_y >= (int)img_h) {
        pDispose(bmp);
        pShutdown(gdip_token);
        FreeLibrary(hGdip);
        write_error(out_path, "Clicked point lies outside the TIF image.");
        return 1;
    }

    /* Pack full image into 1-bit-per-pixel bitmap (1 = black, 0 = white) */
    packed_stride = ((size_t)img_w + 7) >> 3;
    packed = (uint8_t*)calloc(packed_stride * (size_t)img_h, 1);
    if (!packed) {
        pDispose(bmp);
        pShutdown(gdip_token);
        FreeLibrary(hGdip);
        write_error(out_path, "Out of memory loading TIF bitmap.");
        return 1;
    }

    {
        UINT y0;
        const UINT strip_h = 256;
        for (y0 = 0; y0 < img_h; y0 += strip_h) {
            UINT cur_h = (y0 + strip_h <= img_h) ? strip_h : (img_h - y0);
            GpRect rect = { 0, (INT)y0, (INT)img_w, (INT)cur_h };
            GpBitmapData bd;
            UINT y, x;
            memset(&bd, 0, sizeof(bd));
            if (pLockBits(bmp, &rect, ImageLockModeRead, PixelFormat32bppARGB, &bd) != 0) {
                free(packed);
                pDispose(bmp);
                pShutdown(gdip_token);
                FreeLibrary(hGdip);
                write_error(out_path, "GdipBitmapLockBits failed reading TIF pixels.");
                return 1;
            }
            for (y = 0; y < cur_h; y++) {
                const uint8_t *src = (const uint8_t*)bd.Scan0 + (intptr_t)y * bd.Stride;
                UINT gy = y0 + y;
                for (x = 0; x < img_w; x++) {
                    int b = src[x * 4 + 0];
                    int g = src[x * 4 + 1];
                    int r = src[x * 4 + 2];
                    int lum = (r * 299 + g * 587 + b * 114) / 1000;
                    if (lum < threshold) {
                        set_bit(packed, packed_stride, (int)x, (int)gy);
                    }
                }
            }
            pUnlockBits(bmp, &bd);
        }
    }

    pDispose(bmp);
    pShutdown(gdip_token);
    FreeLibrary(hGdip);

    /* Adaptive ROI expansion loop */
    {
        int roi_half_sizes[4] = { 1024, 2048, 4096, 1000000 };
        int pass;
        int ok = 0;
        char err_buf[256] = "Tracing failed.";
        int used_sx = seed_x, used_sy = seed_y, bridges_kept = 0, n_pts = 0;
        double cx = 0.0, cy = 0.0, area_px = 0.0;
        PtD *pts = NULL;

        for (pass = 0; pass < 4; pass++) {
            int half = roi_half_sizes[pass];
            int x0 = seed_x - half; if (x0 < 0) x0 = 0;
            int y0 = seed_y - half; if (y0 < 0) y0 = 0;
            int x1 = seed_x + half; if (x1 >= (int)img_w) x1 = (int)img_w - 1;
            int y1 = seed_y + half; if (y1 >= (int)img_h) y1 = (int)img_h - 1;
            int rw = x1 - x0 + 1;
            int rh = y1 - y0 + 1;
            int need_expand = 0;

            ok = solve_roi(packed, packed_stride, (int)img_w, (int)img_h,
                           x0, y0, rw, rh, seed_x, seed_y,
                           max_gap, min_area_px, simplify_eps, centerline_mode,
                           &need_expand, &used_sx, &used_sy,
                           &cx, &cy, &area_px, &bridges_kept, &pts, &n_pts, err_buf);
            if (ok) break;
            if (!need_expand) break;
            if (x0 == 0 && y0 == 0 && rw == (int)img_w && rh == (int)img_h) break;
        }

        free(packed);

        if (!ok) {
            write_error(out_path, err_buf);
            return 1;
        }

        /* Atomic output write */
        {
            char tmp_path[MAX_PATH];
            FILE *of;
            int i;
            snprintf(tmp_path, sizeof(tmp_path), "%s.tmp", out_path);
            of = fopen(tmp_path, "w");
            if (!of) of = fopen(out_path, "w");
            if (!of) {
                free(pts);
                return 1;
            }
            fprintf(of, "OK\n");
            fprintf(of, "IMG %u %u\n", img_w, img_h);
            fprintf(of, "SEED %d %d\n", used_sx, used_sy);
            fprintf(of, "CENTER %.4f %.4f\n", cx, cy);
            fprintf(of, "AREA_PX %.2f\n", area_px);
            fprintf(of, "BRIDGES %d\n", bridges_kept);
            fprintf(of, "POINTS %d\n", n_pts);
            for (i = 0; i < n_pts; i++) {
                fprintf(of, "%.4f %.4f\n", pts[i].x, pts[i].y);
            }
            fclose(of);
            if (strcmp(tmp_path, out_path) != 0) {
                MoveFileExA(tmp_path, out_path, MOVEFILE_REPLACE_EXISTING);
            }
        }
        free(pts);
    }

    return 0;
}