/*
 * ca_raylib.c — 8-bit Cellular Automaton with non-equilibrium stats
 *
 * Build (Linux/macOS):
 *   gcc ca_raylib.c -o ca -lraylib -lm
 *
 * Build (Windows):
 *   gcc ca_raylib.c -o ca.exe -lraylib -lwinmm -lgdi32 -lopengl32 -lm
 *
 * Requires raylib 4.x: https://www.raylib.com/
 */

#include "raylib.h"
#include "raymath.h"
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifdef __EMSCRIPTEN__
#include <emscripten/emscripten.h>
#endif

/* ── Grid ─────────────────────────────────────────────────────────────────── */
#define W 512
#define H 512

/* ── Hash table (power of 2) ─────────────────────────────────────────────── */
#define N (1 << 20)

/* ── Pattern chart ────────────────────────────────────────────────────────── */
#define TOP_K_MAX 10000

/* ── Layout: [CHART_W | W grid | PANEL_W] ────────────────────────────────── */
#define CHART_W     480
#define PANEL_W     250
#define WIN_W_FULL  (CHART_W + W + PANEL_W)
#define WIN_W_SLIM  (W + PANEL_W)
#define WIN_H       H

static int grid_x = 0;

/* ==========================================================================
 * Types
 * ========================================================================== */

typedef struct {
    uint64_t key;
    uint8_t  neighbors[9];
    uint32_t count;
    uint8_t  used;
} Entry;

/*
 * EqEntry — one pattern in the equilibrium reference.
 *
 * The equilibrium is built by calling [E] one or more times.
 * Each call is treated as one snapshot sample.  We maintain a
 * simple running average:  prob = sum_of_counts / (snapshots * W*H).
 *
 * Clicking [E] again merges the new snapshot into the average:
 *   new_avg = (old_avg * snapshots + new_count/W*H) / (snapshots+1)
 * This is a uniform average over manually-chosen frames, not
 * automatic per-sim-step accumulation.
 *
 * [A] clears the whole equilibrium table entirely.
 */
typedef struct {
    uint64_t key;
    float    prob;       /* running average probability across snapshots */
    uint64_t sum_count;  /* cumulative raw counts across snapshots       */
    uint32_t snapshots;  /* number of [E] presses that contributed       */
} EqEntry;

typedef struct { uint64_t key; int idx; uint8_t used; } EqLookup;

/* ==========================================================================
 * Globals
 * ========================================================================== */

static uint8_t  grid[W * H];
static uint8_t  grid_t[W * H];
static Color    pixels[W * H];
static Entry    table[N];

/* Rule */
static uint32_t random_seed    = 0;
static int      inertia_thresh = 220;
static int      trickle_rate   = 2;

/* Viz */
static bool show_surprisal = true;

/* Chart */
static bool chart_open      = false;
static int  chart_show_k    = 64;
static bool chart_log_scale = true;

/* Stats */
static uint32_t max_count_seen = 1;

/* Surprisal ceiling */
static int surprisal_ceil = 1000;

/* Equilibrium — heap-allocated, rebuilt on each [A] */
static EqEntry  *eq_entries  = NULL;
static int       eq_count    = 0;      /* number of distinct patterns in eq */
static bool      eq_set      = false;
static EqLookup *eq_lookup   = NULL;
static uint32_t  eq_snapshots = 0;     /* total [E] presses so far          */

/* ── Novel-pattern count history (ring buffer) ───────────────────────────
 * Each sim step, when eq is set, we count how many live patterns are NOT
 * in the equilibrium table and push that number here.  The inset plot in
 * the chart panel draws this as a line over the last NOVEL_HIST frames.
 * When eq is cleared the buffer resets.
 */
#define NOVEL_HIST 120
static uint32_t novel_hist[NOVEL_HIST];   /* ring buffer of novel counts  */
static int      novel_head = 0;           /* next write position           */
static int      novel_filled = 0;         /* how many slots are valid      */
static uint32_t novel_max = 1;            /* running max for y-axis scale  */

static void novel_push(uint32_t count) {
    novel_hist[novel_head] = count;
    novel_head = (novel_head + 1) % NOVEL_HIST;
    if(novel_filled < NOVEL_HIST) novel_filled++;
    /* recompute running max over the filled window */
    novel_max = 1;
    for(int i=0;i<novel_filled;i++)
        if(novel_hist[i]>novel_max) novel_max=novel_hist[i];
}

static void novel_reset(void) {
    novel_head=0; novel_filled=0; novel_max=1;
    memset(novel_hist,0,sizeof(novel_hist));
}

/* Retrieve element i (0=oldest, novel_filled-1=newest) from ring buffer */
static uint32_t novel_get(int i) {
    int idx = (novel_head - novel_filled + i + NOVEL_HIST*2) % NOVEL_HIST;
    return novel_hist[idx];
}

/* ── Average surprisal history (ring buffer, same size as novel) ─────────
 * Surprisal per cell = -log2(p_eq).  Novel patterns → surprisal clamped
 * to 1.0 (maximum).  We average over all W*H cell-neighbourhoods each step.
 * Only meaningful when eq is set; resets alongside novel buffer.
 */
static float    surp_hist[NOVEL_HIST];
static int      surp_head   = 0;
static int      surp_filled = 0;
static float    surp_max    = 1.0f;

static void surp_push(float val){
    surp_hist[surp_head]=val;
    surp_head=(surp_head+1)%NOVEL_HIST;
    if(surp_filled<NOVEL_HIST)surp_filled++;
    surp_max=1e-6f;
    for(int i=0;i<surp_filled;i++)
        if(surp_hist[i]>surp_max)surp_max=surp_hist[i];
}

static void surp_reset(void){
    surp_head=0;surp_filled=0;surp_max=1.0f;
    memset(surp_hist,0,sizeof(surp_hist));
}

static float surp_get(int i){
    int idx=(surp_head-surp_filled+i+NOVEL_HIST*2)%NOVEL_HIST;
    return surp_hist[idx];
}

/* ── Text-box state for the x-limit input ────────────────────────────────
 * A minimal single-field text entry: click to focus, type digits, Enter or
 * click-away to commit.  Stored as a string so the user can edit freely.
 */
#define TBOX_CAP 8
static char  tbox_buf[TBOX_CAP]="64";  /* display text               */
static bool  tbox_focused=false;        /* is the box receiving input? */

/* ── Live distribution averaging ─────────────────────────────────────────
 * Exponential moving average of live_counts over the last avg_window frames.
 * alpha = 1/avg_window  (window=1 → alpha=1 → no averaging, instant response)
 * Updated each sim step from the raw per-rank counts.
 * Heap-allocated to TOP_K_MAX floats; reallocated if TOP_K_MAX changes.
 */
static float *live_avg     = NULL;   /* EMA array, length TOP_K_MAX          */
static int    avg_window   = 1;      /* user-set window size, 1 = off        */

#define AVG_TBOX_CAP 6
static char  avg_tbox_buf[AVG_TBOX_CAP] = "1";
static bool  avg_tbox_focused = false;

/* Toggle flags for the two insets */
static bool show_novel_inset  = true;
static bool show_surp_inset   = true;

/* Zoom / pan */
static float view_x = 0, view_y = 0, view_w = W, view_h = H;
static bool  panning = false;
static float pan_start_mx, pan_start_my, pan_start_vx, pan_start_vy;

/* Slider drag */
typedef enum {
    DRAG_NONE=-1,
    DRAG_INERTIA, DRAG_TRICKLE, DRAG_SCEIL, DRAG_SIM_RATE
} DragTarget;
static DragTarget drag_active = DRAG_NONE;

/* Sim rate (steps/sec); display always at 60 fps */
static int    sim_rate  = 30;
static double sim_accum = 0.0;
static double last_time = 0.0;

/* ==========================================================================
 * Hash table
 * ========================================================================== */

static uint64_t hash9(const uint8_t a[9]) {
    uint64_t h=1469598103934665603ULL;
    for(int i=0;i<9;i++){h^=(uint64_t)a[i];h*=1099511628211ULL;}
    return h;
}

static Entry *ht_lookup(const uint8_t a[9]) {
    uint64_t h=hash9(a); uint32_t i=(uint32_t)(h&(N-1));
    while(table[i].used){if(table[i].key==h)return &table[i];i=(i+1)&(N-1);}
    return NULL;
}

static Entry *ht_lookup_key(uint64_t h) {
    uint32_t i=(uint32_t)(h&(N-1));
    while(table[i].used){if(table[i].key==h)return &table[i];i=(i+1)&(N-1);}
    return NULL;
}

static void ht_add(const uint8_t a[9]) {
    uint64_t h=hash9(a); uint32_t i=(uint32_t)(h&(N-1));
    while(table[i].used&&table[i].key!=h)i=(i+1)&(N-1);
    if(!table[i].used){
        table[i].used=1;table[i].key=h;
        memcpy(table[i].neighbors,a,9);table[i].count=1;
    } else table[i].count++;
}

/* ==========================================================================
 * Equilibrium LUT helpers
 * ========================================================================== */

static void eqlut_insert(uint64_t key, int idx) {
    uint32_t i=(uint32_t)(key&(N-1));
    while(eq_lookup[i].used)i=(i+1)&(N-1);
    eq_lookup[i].used=1;eq_lookup[i].key=key;eq_lookup[i].idx=idx;
}

static int eqlut_find(uint64_t key) {
    if(!eq_set)return -1;
    uint32_t i=(uint32_t)(key&(N-1));
    while(eq_lookup[i].used){
        if(eq_lookup[i].key==key)return eq_lookup[i].idx;
        i=(i+1)&(N-1);
    }
    return -1;
}

/* ==========================================================================
 * Clear equilibrium entirely  [A]
 * ========================================================================== */

static void clear_equilibrium(void) {
    free(eq_entries); eq_entries=NULL;
    eq_count=0; eq_set=false; eq_snapshots=0;
    memset(eq_lookup,0,sizeof(EqLookup)*N);
    novel_reset();
    surp_reset();
    if(live_avg)memset(live_avg,0,sizeof(float)*TOP_K_MAX);
}

/* ==========================================================================
 * Merge snapshot into equilibrium  [E]
 *
 * On first call: initialises the table from the current frame.
 * On subsequent calls: merges the current frame's counts into the running
 * average using sum_count accumulation.  Patterns only in the new snapshot
 * (not yet in the eq table) are inserted with their current count; this
 * expands the eq table monotonically.
 *
 * The result is:  prob[i] = sum_count[i] / (snapshots * W*H)
 * i.e. the straight arithmetic mean probability over all [E] presses.
 *
 * The eq_entries array is then re-sorted by descending average probability
 * so the ranking always reflects the averaged distribution.
 * ========================================================================== */

static int cmp_entry_desc(const void *a,const void *b){
    const Entry*ea=a,*eb=b;
    return (eb->count>ea->count)-(eb->count<ea->count);
}

static int cmp_eq_desc(const void *a,const void *b){
    const EqEntry*ea=a,*eb=b;
    return (eb->prob>ea->prob)-(eb->prob<ea->prob);
}

static void merge_equilibrium(void) {
    /* Collect live entries */
    int n=0;
    for(int i=0;i<N;i++)if(table[i].used)n++;
    if(n==0)return;

    Entry *snap=(Entry*)malloc(sizeof(Entry)*n);
    int j=0;
    for(int i=0;i<N;i++)if(table[i].used)snap[j++]=table[i];
    qsort(snap,n,sizeof(Entry),cmp_entry_desc);

    float total=(float)(W*H);

    if(!eq_set){
        /* First snapshot: initialise from scratch */
        eq_entries=(EqEntry*)malloc(sizeof(EqEntry)*n);
        eq_count=n;
        memset(eq_lookup,0,sizeof(EqLookup)*N);
        for(int i=0;i<n;i++){
            eq_entries[i].key       =snap[i].key;
            eq_entries[i].sum_count =snap[i].count;
            eq_entries[i].snapshots =1;
            eq_entries[i].prob      =(float)snap[i].count/total;
            eqlut_insert(snap[i].key,i);
        }
        eq_set=true;
        eq_snapshots=1;
    } else {
        /* Subsequent snapshot: merge counts, possibly expand table */
        eq_snapshots++;

        /* Update existing entries */
        for(int i=0;i<eq_count;i++){
            /* find this eq pattern in the new snapshot */
            Entry *live=ht_lookup_key(eq_entries[i].key);
            uint32_t c=live?live->count:0;
            eq_entries[i].sum_count+=c;
            eq_entries[i].snapshots++;
            eq_entries[i].prob=(float)eq_entries[i].sum_count/
                               ((float)eq_entries[i].snapshots*total);
        }

        /* Find patterns in the new snapshot not yet in eq: insert them */
        int new_patterns=0;
        for(int si=0;si<n;si++){
            if(eqlut_find(snap[si].key)<0)new_patterns++;
        }
        if(new_patterns>0){
            EqEntry *grown=(EqEntry*)realloc(eq_entries,
                sizeof(EqEntry)*(eq_count+new_patterns));
            if(grown){
                eq_entries=grown;
                for(int si=0;si<n;si++){
                    if(eqlut_find(snap[si].key)<0){
                        int idx=eq_count++;
                        eq_entries[idx].key      =snap[si].key;
                        eq_entries[idx].sum_count=snap[si].count;
                        eq_entries[idx].snapshots=1;
                        eq_entries[idx].prob=(float)snap[si].count/total;
                        eqlut_insert(snap[si].key,idx);
                    }
                }
            }
        }

        /* Re-sort by average probability so chart rank order stays meaningful */
        qsort(eq_entries,eq_count,sizeof(EqEntry),cmp_eq_desc);
        /* Rebuild LUT because sort changed indices */
        memset(eq_lookup,0,sizeof(EqLookup)*N);
        for(int i=0;i<eq_count;i++)
            eqlut_insert(eq_entries[i].key,i);
    }

    free(snap);
    printf("Eq snapshot %u: %d patterns\n",eq_snapshots,eq_count);
}

/* ==========================================================================
 * Grid helpers
 * ========================================================================== */

static void init_grid(void){
    for(int i=0;i<W*H;i++)grid[i]=(uint8_t)(rand()&0xFF);
}

static void trickle_at(int x,int y){
    uint8_t n[9];int c=0;
    for(int j=0;j<9;j++)n[j]=(uint8_t)(rand()&0xFF);
    for(int dy=-1;dy<=1;dy++)for(int dx=-1;dx<=1;dx++){
        int nx=(x+dx+W)%W,ny=(y+dy+H)%H;
        grid[ny*W+nx]=n[c++];
    }
}

static void trickle(void){trickle_at(rand()%W,rand()%H);}

/* ==========================================================================
 * CA rule
 * ========================================================================== */

static uint8_t mix9(const uint8_t a[9],uint8_t seed){
    uint32_t x=seed^random_seed;
    for(int i=0;i<9;i++){x^=a[i];x*=0x9e3779b9u;x=(x<<13)|(x>>19);}
    x^=x>>16;x*=0x85ebca6bu;x^=x>>13;x*=0xc2b2ae35u;x^=x>>16;
    if((int)(x>>24)<inertia_thresh)return seed;
    return(uint8_t)x;
}

/* ==========================================================================
 * Update + pixel generation
 *
 * Surprisal coloring: always plain log-frequency.
 *   high count → black (low surprisal / common)
 *   count 0/1  → white (high surprisal / rare)
 * The equilibrium snapshot has NO effect on grid coloring.
 * ========================================================================== */

static void update_and_render(void){
    memset(table,0,sizeof(table));
    for(int t=0;t<trickle_rate;t++)trickle();

    for(int i=0;i<W*H;i++){
        uint8_t neigs[9];
        int x=i%W,y=i/W,c=0;
        for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++){
            int nx=(x+dx+W)%W,ny=(y+dy+H)%H;
            neigs[c++]=grid[ny*W+nx];
        }
        grid_t[i]=mix9(neigs,1);
        ht_add(neigs);
    }

    max_count_seen=1;
    for(int i=0;i<N;i++)
        if(table[i].used&&table[i].count>max_count_seen)
            max_count_seen=table[i].count;

    /* Pixel pass — plain log-frequency surprisal regardless of eq state */
    {
        float lo=logf(2.0f);
        float hi=logf((float)surprisal_ceil+1.0f);
        if(hi<=lo)hi=lo+1.0f;

        for(int i=0;i<W*H;i++){
            if(show_surprisal){
                uint8_t neigs[9];
                int x=i%W,y=i/W,c=0;
                for(int dx=-1;dx<=1;dx++)for(int dy=-1;dy<=1;dy++){
                    int nx=(x+dx+W)%W,ny=(y+dy+H)%H;
                    neigs[c++]=grid[ny*W+nx];
                }
                Entry *e=ht_lookup(neigs);
                int cnt=e?(int)e->count:0;
                uint8_t s;
                if(cnt<=1){
                    s=255;
                } else {
                    float lc=logf((float)cnt+1.0f);
                    float t=(lc-lo)/(hi-lo);
                    if(t<0.0f)t=0.0f;if(t>1.0f)t=1.0f;
                    s=(uint8_t)(255.0f*(1.0f-t));
                }
                pixels[i]=(Color){s,s,s,255};
            } else {
                uint8_t v=grid[i];
                pixels[i]=(Color){v,v,v,255};
            }
        }
    }
    memcpy(grid,grid_t,W*H);

    /* Update live distribution EMA (used by chart when avg_window > 1) */
    if(live_avg){
        float alpha = (avg_window<=1) ? 1.0f : 1.0f/(float)avg_window;
        /* We iterate in eq-rank order when eq is set, plain hash scan otherwise.
         * Since build_chart_data handles the full sorted view at draw time,
         * here we just do a direct per-slot EMA over the hash table so the
         * averaged counts stay aligned with the same keys. */
        if(alpha>=1.0f){
            /* No averaging: copy raw counts directly */
            for(int i=0;i<N;i++){
                if(table[i].used){
                    /* find rank of this key — only feasible for eq mode */
                    int idx=eqlut_find(table[i].key);
                    if(idx>=0&&idx<TOP_K_MAX)
                        live_avg[idx]=(float)table[i].count;
                }
            }
        } else {
            /* Decay existing averages first (accounts for patterns that vanished) */
            for(int i=0;i<TOP_K_MAX;i++)
                live_avg[i]*=(1.0f-alpha);
            /* Add current frame's contribution */
            for(int i=0;i<N;i++){
                if(table[i].used){
                    int idx=eqlut_find(table[i].key);
                    if(idx>=0&&idx<TOP_K_MAX)
                        live_avg[idx]+=alpha*(float)table[i].count;
                }
            }
        }
    }

    /* Count novel patterns and compute average surprisal; push both histories */
    if(eq_set){
        uint32_t novel=0;
        double surp_sum=0.0;
        for(int i=0;i<N;i++){
            if(!table[i].used)continue;
            int eq_idx=eqlut_find(table[i].key);
            if(eq_idx<0){
                /* Novel pattern: count it; contributes max surprisal (1.0)
                 * weighted by how many cells carry it this frame */
                novel++;
                surp_sum += 1.0 * table[i].count;
            } else {
                /* Known pattern: surprisal = -log2(p_eq), clamped to [0,1] */
                float p=eq_entries[eq_idx].prob;
                float s=(p>0.0f)?(-log2f(p)):1.0f;
                /* Normalise to [0,1]: p_min ≈ 1/(W*H), so -log2(1/(W*H))
                 * = log2(W*H) ≈ 18.0.  Clamp at 1. */
                s=s/18.0f; if(s>1.0f)s=1.0f;
                surp_sum += (double)s * table[i].count;
            }
        }
        novel_push(novel);
        float avg_surp=(float)(surp_sum/(double)(W*H));
        surp_push(avg_surp);
        /* Debug: print first surp value so we can verify it's nonzero */
        static int _dbg=0; if(!_dbg&&avg_surp>0.0f){
            printf("First surp push: %.6f  novel=%u\n",avg_surp,novel);
            _dbg=1;
        }
    }
}

/* ==========================================================================
 * Build chart data
 *
 * Returns two arrays of length vis_k:
 *   live_counts[]  — current frame counts, for the orange curve
 *   eq_probs[]     — averaged equilibrium probability, for the cyan curve
 *                    (0 if pattern not in eq)
 *
 * X-axis layout (when eq is set):
 *   [0 .. eq_count-1]   : patterns in equilibrium order (by avg prob)
 *   [eq_count .. vis_k) : novel patterns (not in eq) sorted by live count
 *
 * When eq is not set:
 *   [0 .. k-1]          : all live patterns sorted by live count
 *
 * Returns the number of entries filled (always vis_k, padded with 0).
 * Sets *eq_boundary to the x-index where the dotted line should go
 * (= eq_count when eq is set, else -1).
 * ========================================================================== */

static void build_chart_data(int vis_k,
                              uint32_t *live_counts, float *eq_probs,
                              int *eq_boundary)
{
    /* Clear output */
    memset(live_counts,0,sizeof(uint32_t)*vis_k);
    memset(eq_probs,   0,sizeof(float)   *vis_k);
    *eq_boundary=-1;

    if(eq_set){
        *eq_boundary=eq_count<vis_k?eq_count:vis_k;

        /* Left region: eq-ranked patterns */
        for(int i=0;i<eq_count&&i<vis_k;i++){
            eq_probs[i]=eq_entries[i].prob;
            Entry *live=ht_lookup_key(eq_entries[i].key);
            live_counts[i]=live?live->count:0;
        }

        /* Right region: novel patterns (not in eq), sorted by live count */
        int right_start=eq_count;
        if(right_start<vis_k){
            /* collect live entries not in eq */
            int cap=(vis_k-right_start)*4+64;
            Entry *novel=(Entry*)malloc(sizeof(Entry)*cap);
            int nf=0;
            for(int i=0;i<N&&nf<cap;i++){
                if(table[i].used&&eqlut_find(table[i].key)<0)
                    novel[nf++]=table[i];
            }
            qsort(novel,nf,sizeof(Entry),cmp_entry_desc);
            for(int i=0;i<nf&&right_start+i<vis_k;i++){
                live_counts[right_start+i]=novel[i].count;
                eq_probs   [right_start+i]=0.0f; /* not in eq */
            }
            free(novel);
        }
    } else {
        /* No eq: just live sorted by count */
        Entry *tmp=(Entry*)malloc(sizeof(Entry)*N);
        int found=0;
        for(int i=0;i<N&&found<vis_k*4;i++)
            if(table[i].used)tmp[found++]=table[i];
        qsort(tmp,found,sizeof(Entry),cmp_entry_desc);
        for(int i=0;i<found&&i<vis_k;i++)
            live_counts[i]=tmp[i].count;
        free(tmp);
    }
}

/* ==========================================================================
 * Zoom / pan
 * ========================================================================== */

static void clamp_view(void){
    if(view_w>W)view_w=W;if(view_h>H)view_h=H;
    if(view_w<4)view_w=4;if(view_h<4)view_h=4;
    if(view_x<0)view_x=0;if(view_y<0)view_y=0;
    if(view_x+view_w>W)view_x=W-view_w;
    if(view_y+view_h>H)view_y=H-view_h;
}

static void zoom_at(float mx,float my,float factor){
    float lx=mx-(float)grid_x;
    float gx=view_x+lx/W*view_w, gy=view_y+my/H*view_h;
    view_w*=factor;view_h*=factor;clamp_view();
    view_x=gx-lx/W*view_w;view_y=gy-my/H*view_h;clamp_view();
}

static void screen_to_grid(float sx,float sy,int *gx,int *gy){
    float lx=sx-(float)grid_x;
    *gx=(int)(view_x+lx/W*view_w);
    *gy=(int)(view_y+sy/H*view_h);
}

/* ==========================================================================
 * UI widgets
 * ========================================================================== */

static bool draw_button(Rectangle r,const char *label,Color col){
    bool hov=CheckCollisionPointRec(GetMousePosition(),r);
    DrawRectangleRounded(r,0.25f,6,hov?ColorBrightness(col,0.15f):col);
    DrawRectangleRoundedLines(r,0.25f,6,ColorBrightness(col,0.4f));
    int fw=MeasureText(label,12);
    DrawText(label,(int)(r.x+(r.width-fw)/2),(int)(r.y+(r.height-12)/2),
             12,(Color){230,230,230,255});
    return hov&&IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
}

static int draw_slider(Rectangle r,const char *label,
                       int val,int lo,int hi,DragTarget id){
    if(label[0])
        DrawText(label,(int)r.x,(int)r.y-16,11,(Color){200,200,200,255});
    DrawRectangleRounded(r,0.5f,6,(Color){50,50,60,255});
    float frac=(float)(val-lo)/(float)(hi-lo);
    DrawRectangleRounded((Rectangle){r.x,r.y,r.width*frac,r.height},
                         0.5f,6,(Color){100,180,255,200});
    DrawCircle((int)(r.x+r.width*frac),(int)(r.y+r.height/2),7,
               (Color){200,220,255,255});
    bool hov=CheckCollisionPointRec(GetMousePosition(),r);
    if(IsMouseButtonPressed(MOUSE_BUTTON_LEFT)&&hov)drag_active=id;
    if(IsMouseButtonReleased(MOUSE_BUTTON_LEFT)&&drag_active==id)drag_active=DRAG_NONE;
    if(drag_active==id){
        float t=(GetMousePosition().x-r.x)/r.width;
        if(t<0)t=0;if(t>1)t=1;
        val=lo+(int)(t*(hi-lo)+0.5f);
    }
    char buf[16];sprintf(buf,"%d",val);
    DrawText(buf,(int)(r.x+r.width-MeasureText(buf,11)),(int)(r.y+r.height+3),
             11,(Color){180,200,255,255});
    return val;
}

/* Simple numeric text box.  Returns committed integer value (clamped to
 * [lo,hi]).  buf/cap/focused are the caller's persistent state. */
static int draw_tbox(int x,int y,int w,int h,
                     const char *label,
                     char *buf,int cap,bool *focused,
                     int lo,int hi)
{
    Rectangle r={(float)x,(float)y,(float)w,(float)h};
    if(label&&label[0])
        DrawText(label,x,y-12,10,(Color){155,175,210,255});
    Color bg=(*focused)?(Color){30,35,55,255}:(Color){20,22,34,255};
    DrawRectangleRounded(r,0.2f,4,bg);
    DrawRectangleRoundedLines(r,0.2f,4,
        (*focused)?(Color){100,140,220,255}:(Color){60,70,100,200});
    {
        char disp[16];
        snprintf(disp,sizeof(disp),"%s%s",buf,(*focused)?"_":"");
        int fw=MeasureText(disp,11);
        DrawText(disp,x+(w-fw)/2,y+(h-11)/2,11,(Color){200,215,255,255});
    }
    if(IsMouseButtonPressed(MOUSE_BUTTON_LEFT))
        *focused=CheckCollisionPointRec(GetMousePosition(),r);
    if(*focused){
        int ch2;
        while((ch2=GetCharPressed())!=0){
            if(ch2>='0'&&ch2<='9'){
                int len=(int)strlen(buf);
                if(len<cap-1){buf[len]=(char)ch2;buf[len+1]='\0';}
            }
        }
        if(IsKeyPressed(KEY_BACKSPACE)){
            int len=(int)strlen(buf);if(len>0)buf[len-1]='\0';
        }
        if(IsKeyPressed(KEY_ENTER)||IsKeyPressed(KEY_KP_ENTER))
            *focused=false;
    }
    int val=atoi(buf);
    if(val<lo)val=lo; if(val>hi)val=hi;
    if(!(*focused))snprintf(buf,cap,"%d",val);
    return val;
}

/* ==========================================================================
 * Chart panel
 *
 * Two curves:
 *   Cyan  — equilibrium average probability (from merged snapshots)
 *   Orange — live current-frame count
 *
 * Dotted vertical line at x = eq_boundary (= eq_count), separating
 * eq-known patterns on the left from novel patterns on the right.
 * ========================================================================== */

static void draw_chart_panel(void) {
    int sx=0,sy=0,sw=CHART_W,sh=WIN_H;

    DrawRectangle(sx,sy,sw,sh,(Color){14,14,22,255});
    DrawLine(sx+sw-1,sy,sx+sw-1,sy+sh,(Color){60,80,120,200});

    /* Title — row 0 */
    DrawText("Distribution",sx+6,sy+4,10,(Color){140,165,205,255});
    /* Subtitle showing mode */
    {
        char sub[80];
        if(eq_set && avg_window>1)
            sprintf(sub,"cyan=eq(%u snap%s)  orange=avg(%d frames)",
                    eq_snapshots,eq_snapshots==1?"":"s",avg_window);
        else if(eq_set)
            sprintf(sub,"cyan=eq (%u snap%s)  orange=live",
                    eq_snapshots,eq_snapshots==1?"":"s");
        else if(avg_window>1)
            sprintf(sub,"orange=avg(%d)  (set eq [E] to compare)",avg_window);
        else
            sprintf(sub,"press [E] to capture equilibrium");
        DrawText(sub,sx+6,sy+16,9,(Color){110,135,175,200});
    }

    /* Row 1 (y=30): text boxes */
    int ctrl_y=sy+30;
    {
        int tby=ctrl_y+1, tbh=14;
        /* inline labels left of each box, no above-label that collides */
        DrawText("Ranks:",sx+6,tby+2,9,(Color){140,160,200,220});
        chart_show_k=draw_tbox(sx+48,tby,72,tbh,"",
                               tbox_buf,TBOX_CAP,&tbox_focused,1,TOP_K_MAX);
        DrawText("Avg:",sx+130,tby+2,9,(Color){140,160,200,220});
        avg_window=draw_tbox(sx+158,tby,62,tbh,"",
                             avg_tbox_buf,AVG_TBOX_CAP,&avg_tbox_focused,1,9999);
    }

    /* Row 2 (y=50): Log/Lin toggle | inset toggles */
    {
        int btn_y=sy+50;
        Rectangle log_btn={(float)(sx+6),(float)btn_y,80.f,15.f};
        if(draw_button(log_btn,chart_log_scale?"Y: Log":"Y: Linear",
                       (Color){50,70,100,255}))
            chart_log_scale=!chart_log_scale;

        Rectangle nb={(float)(sx+92),(float)btn_y,50.f,15.f};
        Color nc=show_novel_inset?(Color){40,110,50,255}:(Color){50,50,60,255};
        if(draw_button(nb,"Novel",nc)) show_novel_inset=!show_novel_inset;

        Rectangle sb={(float)(sx+148),(float)btn_y,50.f,15.f};
        Color sc=show_surp_inset?(Color){110,70,40,255}:(Color){50,50,60,255};
        if(draw_button(sb,"Surp.",sc)) show_surp_inset=!show_surp_inset;
    }

    int vis_k=chart_show_k;

    /* Build data arrays */
    uint32_t *live_counts=(uint32_t*)malloc(sizeof(uint32_t)*vis_k);
    float    *eq_probs   =(float*)   malloc(sizeof(float)   *vis_k);
    int       eq_boundary;
    build_chart_data(vis_k,live_counts,eq_probs,&eq_boundary);

    /* Chart area — mt=72 for three control rows */
    int ml=44,mr=6,mt=72,mb=22;
    int cx=sx+ml,cy=sy+mt,cw=sw-ml-mr,ch=sh-mt-mb;
    float live_total=(float)(W*H);

    /* Y reference: max of eq rank-1 prob and live rank-1 count */
    float ref_count=(float)(live_counts[0]>0?live_counts[0]:1);
    if(eq_set){
        float eq_ref=eq_entries[0].prob*live_total;
        if(eq_ref>ref_count)ref_count=eq_ref;
    }
    float ref=chart_log_scale?logf(ref_count+1.0f):ref_count;

    /* Y axis ticks */
    for(int tick=0;tick<=4;tick++){
        int ty=cy+ch-(int)((float)ch*tick/4.f);
        DrawLine(cx-3,ty,cx,ty,(Color){70,75,100,200});
        float f=(float)tick/4.f;
        uint32_t tv=chart_log_scale?(uint32_t)(expf(ref*f)-1.f):(uint32_t)(ref*f);
        char buf[20];sprintf(buf,"%u",tv);
        DrawText(buf,cx-MeasureText(buf,8)-3,ty-4,8,(Color){85,95,120,200});
    }

    /* Helper macros */
    #define Y_FOR_COUNT(cnt) \
        (cy+ch-(int)((chart_log_scale \
            ? logf((float)(cnt)+1.0f) \
            : (float)(cnt)) \
            / (ref+1e-9f) * (float)ch))
    #define Y_FOR_PROB(p) Y_FOR_COUNT((p)*live_total)
    /* Note: Y_FOR_COUNT accepts both uint32_t and float via the (float) cast */

    /* Pixel x → rank mapping */
    #define RANK_AT(px) ((int)((float)(px)/(float)cw*(float)vis_k))

    /* ── Cyan: equilibrium average ───────────────────────────────────────── */
    if(eq_set){
        int prev_y=-1;
        for(int px=0;px<cw;px++){
            int rank=RANK_AT(px); if(rank>=vis_k)rank=vis_k-1;
            float p=(rank<eq_boundary)?eq_probs[rank]:0.0f;
            int y=Y_FOR_PROB(p); if(y<cy)y=cy;
            DrawLine(cx+px,y,cx+px,cy+ch,(Color){40,150,160,45});
            if(prev_y>=0)DrawLine(cx+px-1,prev_y,cx+px,y,(Color){70,210,225,210});
            prev_y=y;
        }
    }

    /* ── Orange: live distribution (averaged if avg_window>1, else raw) ─── */
    {
        bool use_avg = (avg_window>1 && eq_set && live_avg);

        /* When averaging is active, draw raw live as a faint ghost first */
        if(use_avg){
            int prev_y=-1;
            for(int px=0;px<cw;px++){
                int rank=RANK_AT(px); if(rank>=vis_k)rank=vis_k-1;
                float cnt=(float)live_counts[rank];
                int y=Y_FOR_COUNT(cnt); if(y<cy)y=cy;
                if(prev_y>=0)DrawLine(cx+px-1,prev_y,cx+px,y,(Color){255,155,55,80});
                prev_y=y;
            }
        }

        /* Main curve: averaged (smooth) or raw */
        int prev_y=-1;
        for(int px=0;px<cw;px++){
            int rank=RANK_AT(px); if(rank>=vis_k)rank=vis_k-1;
            float cnt;
            if(use_avg && rank<TOP_K_MAX)
                cnt=live_avg[rank];
            else
                cnt=(float)live_counts[rank];
            int y=Y_FOR_COUNT(cnt); if(y<cy)y=cy;
            DrawLine(cx+px,y,cx+px,cy+ch,(Color){220,110,35,38});
            if(prev_y>=0)DrawLine(cx+px-1,prev_y,cx+px,y,(Color){255,155,55,235});
            prev_y=y;
        }
    }

    /* ── Dotted vertical boundary line ──────────────────────────────────── */
    if(eq_set&&eq_boundary>0&&eq_boundary<vis_k){
        int bx=cx+(int)((float)eq_boundary/(float)vis_k*(float)cw);
        for(int dy=0;dy<ch;dy+=6)
            DrawLine(bx,cy+dy,bx,cy+dy+3,(Color){180,180,100,180});
        /* label */
        char lbl[32];sprintf(lbl,"%d eq",eq_boundary);
        DrawText(lbl,bx+2,cy+2,8,(Color){200,200,100,200});
    }

    #undef Y_FOR_COUNT
    #undef Y_FOR_PROB
    #undef RANK_AT

    /* ── Hover tooltip — drawn inside chart area to avoid overlapping controls */
    {
        int mx=(int)GetMousePosition().x;
        if(mx>=cx&&mx<cx+cw){
            int rank=(int)((float)(mx-cx)/(float)cw*(float)vis_k);
            if(rank>=0&&rank<vis_k){
                uint32_t lc=live_counts[rank];
                char buf[200];
                if(eq_set){
                    bool is_eq=(rank<eq_boundary);
                    float ep=is_eq?eq_probs[rank]:0.0f;
                    if(is_eq)
                        sprintf(buf,"eq-rank %d | live %.4f%% | eq-avg %.4f%%",
                                rank+1,100.f*lc/live_total,100.f*ep);
                    else
                        sprintf(buf,"novel rank %d (beyond eq) | live %.4f%%",
                                rank-eq_boundary+1,100.f*lc/live_total);
                } else {
                    sprintf(buf,"rank %d | count %u (%.4f%%)",
                            rank+1,lc,100.f*lc/live_total);
                }
                int tw=MeasureText(buf,10);
                int tx=mx-tw/2;
                if(tx<sx+2)tx=sx+2;
                if(tx+tw>sx+sw-2)tx=sx+sw-2-tw;
                /* Draw in the lower half of the chart to avoid the eq boundary
                 * label and inset titles which live near cy */
                int tooltip_y=cy+ch/2-7;
                DrawRectangle(tx-2,tooltip_y,tw+4,14,(Color){8,8,18,230});
                DrawText(buf,tx,tooltip_y+2,10,WHITE);
                DrawLine(mx,cy,mx,cy+ch,(Color){200,200,200,70});
            }
        }
    }

    /* Axes */
    DrawLine(cx,cy,cx,cy+ch,(Color){85,88,115,220});
    DrawLine(cx,cy+ch,cx+cw,cy+ch,(Color){85,88,115,220});
    DrawText("rank 1",cx,cy+ch+3,8,GRAY);
    {char b[24];sprintf(b,"rank %d",vis_k);
     DrawText(b,cx+cw-MeasureText(b,8),cy+ch+3,8,GRAY);}

    /* ── Inset time-series plot helper ──────────────────────────────────── */
    /* Declared as a nested-scope local function via a helper struct isn't
     * possible in C99, so we use a small static function defined before
     * draw_chart_panel is called.  Parameters passed directly here. */
    /* (inset drawing is done inline below) */

    if(eq_set){
        int iw=(int)(cw*0.42f), ih=(int)(ch*0.27f);
        int inset_x=cx+cw-iw;
        int gap=4;
        int cursor_iy=cy+4;

        /* ── Novel patterns inset ─────────────────────────────────────────── */
        if(show_novel_inset&&novel_filled>=1){
            int _ix=inset_x, _iy=cursor_iy;
            Color lc={100,220,120,230};
            Color bc={70,100,70,180};
            DrawRectangle(_ix-2,_iy-2,iw+4,ih+4,(Color){8,8,16,215});
            DrawRectangleLines(_ix-2,_iy-2,iw+4,ih+4,bc);
            DrawText("Novel patterns",_ix,_iy,8,lc);
            int _ity=_iy+11, _itch=ih-11-14;
            float _ymax=(float)novel_max; if(_ymax<1.f)_ymax=1.f;
            for(int _t=0;_t<=2;_t++){
                int _ty=_ity+_itch-(int)((float)_itch*_t/2.f);
                DrawLine(_ix-2,_ty,_ix,_ty,bc);
                char _b[20];sprintf(_b,"%u",(uint32_t)(_ymax*_t/2.f));
                DrawText(_b,_ix-2-MeasureText(_b,7),_ty-3,7,(Color){100,120,100,200});
            }
            int _prev=-1;
            for(int _pi=0;_pi<iw;_pi++){
                int _hi=(int)((float)_pi/(float)(iw>1?iw-1:1)*(float)(novel_filled>1?novel_filled-1:0));
                float _v=(float)novel_get(_hi);
                int _py=_ity+_itch-(int)(_v/_ymax*(float)_itch);
                if(_py<_ity)_py=_ity; if(_py>_ity+_itch)_py=_ity+_itch;
                if(_prev>=0)DrawLine(_ix+_pi-1,_prev,_ix+_pi,_py,lc);
                _prev=_py;
            }
            DrawLine(_ix,_ity+_itch,_ix+iw,_ity+_itch,bc);
            char _nb[32];sprintf(_nb,"now: %u",novel_get(novel_filled-1));
            DrawText(_nb,_ix,_iy+ih-10,8,(Color){120,230,140,240});
            cursor_iy+=ih+gap;
        }

        /* ── Average surprisal inset ──────────────────────────────────────── */
        if(show_surp_inset&&surp_filled>=1){
            int _ix=inset_x, _iy=cursor_iy;
            Color lc={255,160,80,230};
            Color bc={110,80,50,180};
            DrawRectangle(_ix-2,_iy-2,iw+4,ih+4,(Color){8,8,16,215});
            DrawRectangleLines(_ix-2,_iy-2,iw+4,ih+4,bc);
            DrawText("Avg surprisal",_ix,_iy,8,lc);
            int _ity=_iy+11, _itch=ih-11-14;
            float _ymax=surp_max; if(_ymax<0.001f)_ymax=0.001f;
            for(int _t=0;_t<=2;_t++){
                int _ty=_ity+_itch-(int)((float)_itch*_t/2.f);
                DrawLine(_ix-2,_ty,_ix,_ty,bc);
                char _b[20];sprintf(_b,"%.3f",_ymax*_t/2.f);
                DrawText(_b,_ix-2-MeasureText(_b,7),_ty-3,7,(Color){110,100,90,200});
            }
            int _prev=-1;
            for(int _pi=0;_pi<iw;_pi++){
                int _hi=(int)((float)_pi/(float)(iw>1?iw-1:1)*(float)(surp_filled>1?surp_filled-1:0));
                float _v=surp_get(_hi);
                int _py=_ity+_itch-(int)(_v/_ymax*(float)_itch);
                if(_py<_ity)_py=_ity; if(_py>_ity+_itch)_py=_ity+_itch;
                if(_prev>=0)DrawLine(_ix+_pi-1,_prev,_ix+_pi,_py,lc);
                _prev=_py;
            }
            DrawLine(_ix,_ity+_itch,_ix+iw,_ity+_itch,bc);
            char _sb[32];sprintf(_sb,"now: %.3f",surp_get(surp_filled-1));
            DrawText(_sb,_ix,_iy+ih-10,8,(Color){255,180,100,240});
        }
    }

    /* Legend */
    {
        int lx=cx+2,ly=cy+4;
        if(eq_set){
            DrawLine(lx,ly+4,lx+14,ly+4,(Color){70,210,225,220});
            DrawText("eq avg",lx+17,ly,9,(Color){100,210,220,255});
            ly+=14;
        }
        DrawLine(lx,ly+4,lx+14,ly+4,(Color){255,155,55,235});
        DrawText("live",lx+17,ly,9,(Color){255,170,80,255});
    }

    free(live_counts);
    free(eq_probs);
}

/* ==========================================================================
 * main
 * ========================================================================== */

/* ==========================================================================
 * main
 * ========================================================================== */

/*
 * For Emscripten we extract the loop body into a separate function and pass
 * it to emscripten_set_main_loop().  For native builds the same function is
 * called directly from a while loop.  All previously-local state that the
 * loop needs is promoted to file-scope statics.
 */

static Texture2D g_tex;
static bool      g_paused    = false;
static bool      g_step_once = false;

static void loop_body(void) {

    /* Window width follows chart visibility — skip SetWindowSize on web */
    {
        int want_w=chart_open?WIN_W_FULL:WIN_W_SLIM;
#ifndef __EMSCRIPTEN__
        if(GetScreenWidth()!=want_w)SetWindowSize(want_w,WIN_H);
        grid_x=chart_open?CHART_W:0;
#else
        /* Canvas is always WIN_W_FULL wide; shift grid right when chart open */
        grid_x=chart_open?CHART_W:0;
        (void)want_w;
#endif
    }

    double now=GetTime();
    double dt=now-last_time; if(dt>0.2)dt=0.2;
    last_time=now;

    Vector2 mp=GetMousePosition();
    bool mouse_on_grid=(mp.x>=(float)grid_x&&mp.x<(float)(grid_x+W)
                        &&mp.y>=0.f&&mp.y<(float)H);

    /* Zoom */
    if(mouse_on_grid){
        float wheel=GetMouseWheelMove();
        if(wheel!=0.f)zoom_at(mp.x,mp.y,wheel>0?0.85f:1.f/0.85f);
    }

    /* Pan */
    if(mouse_on_grid){
        bool pr=IsMouseButtonPressed(MOUSE_BUTTON_RIGHT)||
                IsMouseButtonPressed(MOUSE_BUTTON_MIDDLE);
        bool re=IsMouseButtonReleased(MOUSE_BUTTON_RIGHT)||
                IsMouseButtonReleased(MOUSE_BUTTON_MIDDLE);
        if(pr&&!panning){
            panning=true;
            pan_start_mx=mp.x;pan_start_my=mp.y;
            pan_start_vx=view_x;pan_start_vy=view_y;
        }
        if(re)panning=false;
        if(panning){
            view_x=pan_start_vx-(mp.x-pan_start_mx)/W*view_w;
            view_y=pan_start_vy-(mp.y-pan_start_my)/H*view_h;
            clamp_view();
        }
    }

    if(IsKeyPressed(KEY_ZERO)||IsKeyPressed(KEY_KP_0))
        {view_x=0;view_y=0;view_w=W;view_h=H;}

    /* Left-click trickle */
    if(mouse_on_grid&&drag_active==DRAG_NONE&&!panning
       &&IsMouseButtonDown(MOUSE_BUTTON_LEFT)){
        int gx,gy;screen_to_grid(mp.x,mp.y,&gx,&gy);
        trickle_at(gx,gy);
    }

    /* Keyboard */
    if(IsKeyPressed(KEY_SPACE))g_paused=!g_paused;
    if(IsKeyPressed(KEY_F)){g_paused=true;g_step_once=true;}
    if(IsKeyPressed(KEY_R))init_grid();
    if(IsKeyPressed(KEY_S)){
        random_seed=(uint32_t)time(NULL)^(uint32_t)(GetTime()*1e6);
        srand(random_seed);
        clear_equilibrium();
    }
    if(IsKeyPressed(KEY_V))show_surprisal=!show_surprisal;
    if(IsKeyPressed(KEY_P))chart_open=!chart_open;
    if(IsKeyPressed(KEY_L))chart_log_scale=!chart_log_scale;
    if(IsKeyPressed(KEY_E))merge_equilibrium();
    if(IsKeyPressed(KEY_A))clear_equilibrium();

    /* Simulation */
    if(!g_paused){
        sim_accum+=dt;
        double step_dt=1.0/(double)sim_rate;
        while(sim_accum>=step_dt){
            update_and_render();
            UpdateTexture(g_tex,pixels);
            sim_accum-=step_dt;
        }
    } else if(g_step_once){
        update_and_render();
        UpdateTexture(g_tex,pixels);
        g_step_once=false;
    } else if(IsMouseButtonDown(MOUSE_BUTTON_LEFT)&&mouse_on_grid){
        update_and_render();
        UpdateTexture(g_tex,pixels);
    }

    /* Draw */
    BeginDrawing();
    ClearBackground((Color){10,10,14,255});

    if(chart_open)draw_chart_panel();

    DrawTexturePro(g_tex,
                   (Rectangle){view_x,view_y,view_w,view_h},
                   (Rectangle){(float)grid_x,0.f,(float)W,(float)H},
                   (Vector2){0,0},0.f,WHITE);

    if(g_paused)
        DrawText("PAUSED   [F]=step   [SPC]=resume",
                 grid_x+6,H-20,12,(Color){255,200,80,210});

    /* Zoom mini-map */
    if(view_w<(float)W){
        char zb[32];sprintf(zb,"%.1fx",(float)W/view_w);
        DrawText(zb,grid_x+6,6,18,(Color){255,220,80,200});
        int mm=52;
        DrawRectangle(grid_x+4,H-mm-22,mm,mm,(Color){0,0,0,140});
        DrawRectangleLines(grid_x+4,H-mm-22,mm,mm,(Color){80,80,100,200});
        DrawRectangle(grid_x+4+(int)(view_x/(float)W*(float)mm),
                      H-mm-22+(int)(view_y/(float)H*(float)mm),
                      (int)(view_w/(float)W*(float)mm)+1,
                      (int)(view_h/(float)H*(float)mm)+1,
                      (Color){255,220,80,100});
        DrawRectangleLines(grid_x+4+(int)(view_x/(float)W*(float)mm),
                           H-mm-22+(int)(view_y/(float)H*(float)mm),
                           (int)(view_w/(float)W*(float)mm)+1,
                           (int)(view_h/(float)H*(float)mm)+1,
                           (Color){255,220,80,220});
    }

    if(mouse_on_grid&&!panning)
        DrawCircleLines((int)mp.x,(int)mp.y,6,(Color){255,200,100,180});

    if(eq_set)DrawCircle(grid_x+W-10,10,6,(Color){60,220,200,220});

    /* Right control panel */
    {
        int px=grid_x+W+8;
        int bw=PANEL_W-16;
        int bbw=(bw-6)/2;
        int bh=26,py=10;

        DrawText("CA Controls",px,py,15,(Color){180,200,255,255});
        py+=22;

        if(draw_button((Rectangle){(float)px,(float)py,(float)bbw,(float)bh},
                       g_paused?"Resume[SPC]":"Pause [SPC]",(Color){60,80,110,255}))
            g_paused=!g_paused;
        if(draw_button((Rectangle){(float)(px+bbw+6),(float)py,(float)bbw,(float)bh},
                       "Step [F]",(Color){50,70,90,255}))
            {g_paused=true;g_step_once=true;}
        py+=bh+5;

        if(draw_button((Rectangle){(float)px,(float)py,(float)bbw,(float)bh},
                       "Init [R]",(Color){50,90,70,255}))
            init_grid();
        if(draw_button((Rectangle){(float)(px+bbw+6),(float)py,(float)bbw,(float)bh},
                       "Rnd  [S]",(Color){90,60,100,255})){
            random_seed=(uint32_t)time(NULL)^(uint32_t)(GetTime()*1e6);
            srand(random_seed);
            clear_equilibrium();
        }
        py+=bh+5;

        if(draw_button((Rectangle){(float)px,(float)py,(float)bbw,(float)bh},
                       show_surprisal?"Surprisal":"Raw Cells",
                       show_surprisal?(Color){100,90,50,255}:(Color){50,80,100,255}))
            show_surprisal=!show_surprisal;
        {
            char elabel[20];
            sprintf(elabel,eq_set?"Eq+1 [E]":"Set Eq[E]");
            if(draw_button((Rectangle){(float)(px+bbw+6),(float)py,(float)bbw,(float)bh},
                           elabel,
                           eq_set?(Color){40,120,100,255}:(Color){40,90,110,255}))
                merge_equilibrium();
        }
        py+=bh+5;

        if(draw_button((Rectangle){(float)px,(float)py,(float)bbw,(float)bh},
                       "Clear Eq[A]",(Color){90,50,60,255}))
            clear_equilibrium();
        if(draw_button((Rectangle){(float)(px+bbw+6),(float)py,(float)bbw,(float)bh},
                       chart_open?"Chart[P]":"Chart[P]",
                       chart_open?(Color){100,60,60,255}:(Color){60,80,90,255}))
            chart_open=!chart_open;
        py+=bh+10;

        inertia_thresh=draw_slider(
            (Rectangle){(float)px,(float)(py+16),(float)bw,9.f},
            "Dead-rule inertia",inertia_thresh,0,255,DRAG_INERTIA);
        py+=40;DrawText("0=reactive  255=frozen",px,py,8,(Color){100,110,130,255});py+=14;

        trickle_rate=draw_slider(
            (Rectangle){(float)px,(float)(py+16),(float)bw,9.f},
            "Trickle rate",trickle_rate,0,40,DRAG_TRICKLE);
        py+=40;DrawText("0=none  40=chaotic",px,py,8,(Color){100,110,130,255});py+=14;

        {
            static int ceil_knob=43;
            ceil_knob=draw_slider(
                (Rectangle){(float)px,(float)(py+16),(float)bw,9.f},
                "Surprisal ceiling",ceil_knob,0,100,DRAG_SCEIL);
            surprisal_ceil=(int)(10.f*powf(50000.f,ceil_knob/100.f));
            py+=40;
            char cb[32];sprintf(cb,"ceil=%d",surprisal_ceil);
            DrawText(cb,px,py,8,(Color){100,110,130,255});py+=14;
        }

        sim_rate=draw_slider(
            (Rectangle){(float)px,(float)(py+16),(float)bw,9.f},
            "Sim steps/sec",sim_rate,1,120,DRAG_SIM_RATE);
        py+=40;DrawText("1=slow-mo  120=fast",px,py,8,(Color){100,110,130,255});py+=14;

        DrawLine(px,py,px+bw,py,(Color){50,55,70,255});py+=5;
        DrawText("Stats",px,py,11,(Color){140,150,180,255});py+=14;
        char buf[64];
        sprintf(buf,"seed 0x%08X",random_seed);
        DrawText(buf,px,py,10,(Color){110,130,150,255});py+=13;
        sprintf(buf,"max freq %u",max_count_seen);
        DrawText(buf,px,py,10,(Color){110,130,150,255});py+=13;
        sprintf(buf,"zoom %.1fx",(float)W/view_w);
        DrawText(buf,px,py,10,(Color){110,130,150,255});py+=13;
        if(eq_set){
            sprintf(buf,"eq: %d patterns",eq_count);
            DrawText(buf,px,py,10,(Color){60,200,180,255});py+=13;
            sprintf(buf,"snapshots: %u",eq_snapshots);
            DrawText(buf,px,py,10,(Color){60,200,180,255});py+=13;
        }
    }

    DrawFPS(grid_x+W+8,WIN_H-18);

    /* ── Horizontal shortcut bar — full window width, bottom 18px ─────────── */
    {
        int total_w=chart_open?WIN_W_FULL:WIN_W_SLIM;
        DrawRectangle(0,WIN_H-18,total_w,18,(Color){8,10,18,230});
        DrawLine(0,WIN_H-18,total_w,WIN_H-18,(Color){40,50,80,200});

        const char *keys=
            "SPC pause  F step  R init  S new-seed  V viz  "
            "E add-eq  A clear-eq  P chart  L log/lin  "
            "0 reset-zoom  scroll zoom  RMB pan  LMB trickle";
        DrawText(keys, 6, WIN_H-13, 9, (Color){100,115,150,220});
    }
    EndDrawing();
}

int main(void){
    random_seed=(uint32_t)time(NULL);
    srand(random_seed);

    eq_lookup=(EqLookup*)calloc(N,sizeof(EqLookup));
    live_avg =(float*)   calloc(TOP_K_MAX,sizeof(float));

#ifndef __EMSCRIPTEN__
    SetConfigFlags(FLAG_WINDOW_RESIZABLE);
    InitWindow(WIN_W_SLIM,WIN_H,"8-bit CA — non-equilibrium stats");
#else
    /* On web the canvas size is fixed at startup — always allocate full width
     * so the chart panel has room without needing to resize the canvas. */
    InitWindow(WIN_W_FULL,WIN_H,"8-bit CA — non-equilibrium stats");
#endif
    SetTargetFPS(60);

    Image img={.data=pixels,.width=W,.height=H,.mipmaps=1,
               .format=PIXELFORMAT_UNCOMPRESSED_R8G8B8A8};
    g_tex=LoadTextureFromImage(img);

    init_grid();
    last_time=GetTime();

#ifdef __EMSCRIPTEN__
    /* 0 fps = let the browser control the frame rate via requestAnimationFrame */
    emscripten_set_main_loop(loop_body, 0, 1);
#else
    while(!WindowShouldClose()) loop_body();

    free(eq_entries);
    free(eq_lookup);
    free(live_avg);
    UnloadTexture(g_tex);
    CloseWindow();
#endif
    return 0;
}
