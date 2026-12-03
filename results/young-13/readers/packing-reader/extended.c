// Verify a preorder tiling tree by adding literal images to one occupied-cell table.
// Build with a C11 compiler. No search code or generated move lists are linked.
#include <errno.h>
#include <inttypes.h>
#include <stdarg.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum {
    MAX_N = 13,
    MAX_AREA = MAX_N * MAX_N,
    MAX_MOVES = 8 * MAX_AREA,
    SOLUTION = 65534,
    CLOSURE = 65535
};

typedef struct {
    int code, top, left;
    int origin, row_step, col_step;
    uint8_t image[MAX_AREA];
} Move;

typedef struct {
    uint16_t move;
    uint8_t cell;
} Pair;

typedef struct {
    uint8_t at[2 * MAX_N + 1];
    int count;
} Added;

static int n, h, w, area, mask, color, move_count;
static Move moves[MAX_MOVES];
static Pair covering[MAX_AREA][MAX_MOVES];
static int covering_count[MAX_AREA];
static uint8_t parity[MAX_AREA];

static int cells[MAX_N], placements[MAX_N], cell_count, placement_count, color_count[2];
static bool selected_cell[MAX_AREA], selected_move[MAX_MOVES], occupied[MAX_AREA];
static uint64_t nodes, pivots, closures, dead, solutions, consumed;
static FILE *stream;
static bool show_first;
static unsigned char input[64 * 1024];
static size_t next, buffered;

static void reject(const char *fmt, ...) {
    fprintf(stderr, "REJECT n=%d box=%dx%d orient=%d color=%d node=%" PRIu64
            " bytes_consumed=%" PRIu64 " ", n, h, w, mask, color, nodes, consumed);
    va_list args;
    va_start(args, fmt);
    vfprintf(stderr, fmt, args);
    va_end(args);
    fputc('\n', stderr);
    exit(1);
}

static int byte_from_stream(void) {
    if (next == buffered) {
        buffered = fread(input, 1, sizeof(input), stream);
        next = 0;
        if (buffered == 0) {
            if (ferror(stream)) reject("certificate read failed");
            return EOF;
        }
    }
    ++consumed;
    return input[next++];
}

static unsigned token(void) {
    int low = byte_from_stream();
    if (low == EOF) reject("certificate ends before next node");
    int high = byte_from_stream();
    if (high == EOF) reject("certificate ends inside a two-byte token");
    return (unsigned)(low + 256 * high);
}

static int argument(const char *s, int low, int high, const char *name) {
    char *end;
    errno = 0;
    long v = strtol(s, &end, 10);
    if (errno || end == s || *end || v < low || v > high) {
        fprintf(stderr, "Invalid %s, expected an integer from %d to %d\n", name, low, high);
        exit(2);
    }
    return (int)v;
}

// A map on this rectangular grid is determined by the image of the origin
// and its step along each nontrivial coordinate. A singleton axis has step 0.
static void prepare_moves(void) {
    for (int code = 0; code < 8; ++code) {
        if (!(mask & (1 << code))) continue;
        bool swap = (code & 4) != 0;
        int height = swap ? w : h, width = swap ? h : w;
        int row_sign = (code & 2) ? -1 : 1, col_sign = (code & 1) ? -1 : 1;
        int dr = swap ? col_sign : row_sign * n;
        int dc = swap ? row_sign * n : col_sign;
        if (h == 1) dr = 0;
        if (w == 1) dc = 0;
        for (int top = 0; top <= n - height; ++top) {
            for (int left = 0; left <= n - width; ++left) {
                int first_row = top + (row_sign < 0 ? height - 1 : 0);
                int first_col = left + (col_sign < 0 ? width - 1 : 0);
                int origin = first_row * n + first_col;
                bool duplicate = false;
                for (int j = 0; j < move_count; ++j) {
                    if (moves[j].origin == origin && moves[j].row_step == dr &&
                        moves[j].col_step == dc) {
                        duplicate = true;
                        break;
                    }
                }
                if (duplicate) continue;
                Move *m = &moves[move_count];
                m->code = code;
                m->top = top;
                m->left = left;
                m->origin = origin;
                m->row_step = dr;
                m->col_step = dc;
                for (int q = 0; q < area; ++q) {
                    int b = origin + dr * (q / w) + dc * (q % w);
                    m->image[q] = (uint8_t)b;
                    covering[b][covering_count[b]++] = (Pair){(uint16_t)move_count, (uint8_t)q};
                }
                ++move_count;
            }
        }
    }
    for (int q = 0; q < area; ++q) {
        if (moves[0].image[q] != (q / w) * n + q % w) reject("first move is not identity");
        parity[q] = (uint8_t)((q / w + q % w) & 1);
    }
}

// Each successful mark stays in place until the whole attempted change is undone.
static bool mark(Added *added, int b) {
    if (occupied[b]) return false;
    occupied[b] = true;
    added->at[added->count++] = (uint8_t)b;
    return true;
}

static void undo(const Added *added) {
    for (int i = 0; i < added->count; ++i) occupied[added->at[i]] = false;
}

static bool add_cell_images(int q, Added *added) {
    if (cell_count >= n || (color && color_count[parity[q]] >= (n + 1) / 2)) return false;
    for (int j = 0; j < placement_count; ++j) {
        if (!mark(added, moves[placements[j]].image[q])) return false;
    }
    return true;
}

// The new point, if any, has already been placed under the old moves.
// The cross pair (t,q) is appended after the images of the old points.
static bool add_move_images(int t, int extra_cell, Added *added) {
    if (placement_count >= n) return false;
    const uint8_t *image = moves[t].image;
    for (int j = 0; j < cell_count; ++j) {
        if (!mark(added, image[cells[j]])) return false;
    }
    return extra_cell < 0 || mark(added, image[extra_cell]);
}

static bool closure_holds(void) {
    bool bottom = false, right = false;
    int count[2] = {0, 0};
    for (int q = 0; q < area; ++q) {
        if (!selected_cell[q]) {
            Added added = {.count = 0};
            bool fits = add_cell_images(q, &added);
            undo(&added);
            if (!fits) continue;
        }
        ++count[parity[q]];
        if (q / w == h - 1) bottom = true;
        if (q % w == w - 1) right = true;
    }
    if (!bottom || !right || count[0] + count[1] < n) return true;
    if (color && (count[0] < n / 2 || count[1] < n / 2)) return true;

    int possible = placement_count;
    for (int t = 0; t < move_count && possible < n; ++t) {
        if (selected_move[t]) continue;
        bool fits = true;
        // A single rigid map sends distinct points to distinct points.
        for (int j = 0; j < cell_count; ++j) {
            if (occupied[moves[t].image[cells[j]]]) {
                fits = false;
                break;
            }
        }
        if (fits) ++possible;
    }
    return possible < n;
}

// For a solution leaf, rebuild the signed coordinate map and recount every
// board cell, independently of the occupied table and the affine image table.
static void verify_solution(void) {
    if (cell_count != n || placement_count != n) reject("solution has the wrong number of cells or copies");
    bool bottom = false, right = false;
    for (int i = 0; i < n; ++i) {
        bottom |= cells[i] / w == h - 1;
        right |= cells[i] % w == w - 1;
    }
    if (!bottom || !right) reject("solution prototype does not have the specified bounding box");

    int literal[MAX_N][MAX_N];
    uint8_t counts[MAX_AREA] = {0};
    for (int j = 0; j < n; ++j) {
        const Move *m = &moves[placements[j]];
        for (int i = 0; i < n; ++i) {
            int r = cells[i] / w, c = cells[i] % w;
            int high_row = h - 1, high_col = w - 1;
            if (m->code & 4) {
                int tmp = r;
                r = c;
                c = tmp;
                high_row = w - 1;
                high_col = h - 1;
            }
            if (m->code & 2) r = high_row - r;
            if (m->code & 1) c = high_col - c;
            r += m->top;
            c += m->left;
            if (r < 0 || r >= n || c < 0 || c >= n) reject("solution leaves board");
            int b = r * n + c;
            if (++counts[b] != 1) reject("solution repeats cell %d", b);
            literal[j][i] = b;
        }
    }
    for (int b = 0; b < n * n; ++b) {
        if (counts[b] != 1) reject("solution misses cell %d", b);
    }
    if (show_first && solutions == 0) {
        printf("{\"n\":%d,\"prototype\":[", n);
        for (int i = 0; i < n; ++i) {
            printf("%s[%d,%d]", i ? "," : "", cells[i] / w, cells[i] % w);
        }
        printf("],\"copies\":[");
        for (int j = 0; j < n; ++j) {
            printf("%s[", j ? "," : "");
            for (int i = 0; i < n; ++i) {
                printf("%s[%d,%d]", i ? "," : "", literal[j][i] / n, literal[j][i] % n);
            }
            printf("]");
        }
        puts("]}");
    }
}

#include "packing_check.h"

static void visit(void) {
    ++nodes;
    unsigned b = token();
    if (b == 65533) { verify_packing(); ++closures; return; }
    if (b == CLOSURE) {
        if (!closure_holds()) reject("no counting rule permits closure");
        ++closures;
        return;
    }
    if (b == SOLUTION) {
        verify_solution();
        ++solutions;
        return;
    }
    if (b >= (unsigned)(n * n) || occupied[b]) reject("bad pivot %u", b);

    ++pivots;
    bool had_child = false;
    bool impossible_cell[MAX_AREA] = {false};
    for (int k = 0; k < covering_count[b]; ++k) {
        Pair p = covering[b][k];
        int q = p.cell, t = p.move;
        bool new_cell = !selected_cell[q], new_move = !selected_move[t];
        if (impossible_cell[q] || (new_move && placement_count == n)) continue;
        Added added = {.count = 0};
        if (new_cell && !add_cell_images(q, &added)) {
            undo(&added);
            impossible_cell[q] = true;
            continue;
        }
        if (new_move && !add_move_images(t, new_cell ? q : -1, &added)) {
            undo(&added);
            continue;
        }
        if (new_cell) {
            cells[cell_count++] = q;
            selected_cell[q] = true;
            ++color_count[parity[q]];
        }
        if (new_move) {
            placements[placement_count++] = t;
            selected_move[t] = true;
        }

        had_child = true;
        visit();

        if (new_move) {
            --placement_count;
            selected_move[t] = false;
        }
        if (new_cell) {
            --cell_count;
            selected_cell[q] = false;
            --color_count[parity[q]];
        }
        undo(&added);
    }
    if (!had_child) ++dead;
}

int main(int argc, char **argv) {
    if (!((argc == 7) || (argc == 8 && strcmp(argv[7], "--show-first") == 0))) {
        fprintf(stderr, "Usage: %s N H W ORIENT_MASK COLOR CERT [--show-first]\n", argv[0]);
        return 2;
    }
    n = argument(argv[1], 1, MAX_N, "N");
    h = argument(argv[2], 1, n, "H");
    w = argument(argv[3], 1, n, "W");
    mask = argument(argv[4], 1, 255, "ORIENT_MASK");
    color = argument(argv[5], 0, 1, "COLOR");
    if (!(mask & 1) || (color && n % 2 == 0)) {
        fprintf(stderr, "Identity must be allowed. COLOR=1 requires an odd board.\n");
        return 2;
    }
    area = h * w;
    show_first = argc == 8;
    stream = fopen(argv[6], "rb");
    if (!stream) {
        perror(argv[6]);
        return 2;
    }
    prepare_moves();
    cells[0] = placements[0] = 0;
    cell_count = placement_count = color_count[0] = 1;
    selected_cell[0] = selected_move[0] = occupied[0] = true;
    visit();
    if (byte_from_stream() != EOF) reject("trailing bytes after root");
    if (fclose(stream)) reject("certificate close failed");
    printf("%s n=%d box=%dx%d orient=%d color=%d moves=%d "
           "{'nodes': %" PRIu64 ", 'pivots': %" PRIu64 ", 'closed': %" PRIu64
           ", 'dead': %" PRIu64 ", 'solutions': %" PRIu64 "}\n",
           solutions ? "ACCEPTED-WITH-SOLUTIONS" : "ACCEPTED-NO-TILING",
           n, h, w, mask, color, move_count, nodes, pivots, closures, dead, solutions);
    return solutions ? 3 : 0;
}
