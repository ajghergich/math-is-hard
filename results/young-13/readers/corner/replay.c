/* Use only the reviewed geometry, tree grammar and packing-leaf checks. */
#define main packing_reader_old_main
#include "../packing-reader/extended.c"
#undef main

enum { INVALID_SEED = 65532 };
static unsigned root_count, bad_seeds;
static int current_codes[4];
static bool reading_root;

static void report_current_root(void) {
    if (reading_root) {
        fprintf(stderr, "at seed %u triple %d %d %d\n", root_count,
                current_codes[1], current_codes[2], current_codes[3]);
    }
}

/* Derive four box translations from the board corners. Read back the unique
 * preimages and range-check all cells using coordinates. Match this geometry
 * to the pre-existing reader's actual move table before installing the seed. */
static bool install_seed(void) {
    cell_count = placement_count = 0;
    memset(selected_cell, 0, sizeof(selected_cell));
    memset(selected_move, 0, sizeof(selected_move));
    memset(occupied, 0, sizeof(occupied));
    memset(color_count, 0, sizeof(color_count));
    for (int j = 0; j < 4; ++j) {
        int code = current_codes[j], high = (code & 4) ? w : h;
        int wide = (code & 4) ? h : w;
        int top = (j & 2) ? n - high : 0, left = (j & 1) ? n - wide : 0;
        int target = ((j & 2) ? n * (n - 1) : 0) + ((j & 1) ? n - 1 : 0);
        int m = -1;
        for (int i = 0; i < move_count; ++i) {
            if (moves[i].code == code && moves[i].top == top && moves[i].left == left) {
                if (m >= 0) reject("ambiguous corner pose");
                m = i;
            }
        }
        if (m < 0 || selected_move[m]) reject("missing or duplicate corner pose");
        int required = -1;
        for (int q = 0; q < area; ++q) {
            int r = (code & 4) ? q % w : q / w;
            int c = (code & 4) ? q / w : q % w;
            if (code & 2) r = high - 1 - r;
            if (code & 1) c = wide - 1 - c;
            int b = n * (top + r) + left + c;
            if (b != moves[m].image[q]) reject("corner pose geometry mismatch");
            if (b == target) {
                if (required >= 0) reject("ambiguous required corner preimage");
                required = q;
            }
        }
        if (required < 0) reject("corner pose does not reach board corner");
        selected_move[m] = true;
        placements[placement_count++] = m;
        if (!selected_cell[required]) {
            selected_cell[required] = true;
            cells[cell_count++] = required;
            ++color_count[parity[required]];
        }
    }
    if (placement_count > n || cell_count > n) return false;
    if (color && (color_count[0] > (n + 1) / 2 || color_count[1] > (n + 1) / 2))
        return false;
    for (int i = 0; i < cell_count; ++i) {
        for (int j = 0; j < placement_count; ++j) {
            int b = moves[placements[j]].image[cells[i]];
            if (occupied[b]) return false;
            occupied[b] = true;
        }
    }
    return true;
}

static int read_code(char **p) {
    while (**p == ' ' || **p == '\t') ++*p;
    if (**p < '0' || **p > '7') return -1;
    return *(*p)++ - '0';
}

int main(int argc, char **argv) {
    if (!(argc == 7 || (argc == 8 && strcmp(argv[7], "--show-first") == 0))) {
        fprintf(stderr, "Usage: %s N H W COLOR TRIPLES CERT [--show-first]\n", argv[0]);
        return 2;
    }
    n = argument(argv[1], 3, MAX_N, "N");
    h = argument(argv[2], 2, n - 1, "H");
    w = argument(argv[3], h, n - 1, "W");
    color = argument(argv[4], 0, 1, "COLOR");
    if (color && !(n & 1)) {
        fputs("COLOR=1 requires an odd board.\n", stderr);
        return 2;
    }
    area = h * w;
    mask = 255;
    show_first = argc == 8;
    FILE *triples = fopen(argv[5], "r");
    if (!triples) { perror(argv[5]); return 2; }
    stream = fopen(argv[6], "rb");
    if (!stream) { perror(argv[6]); return 2; }
    prepare_moves();
    if (atexit(report_current_root)) reject("cannot set failure report");
    bool seen[8][8][8] = {{{false}}};
    /* Read each row byte by byte so embedded NUL cannot hide extra input. */
    for (;;) {
        char line[128];
        int ch, length = 0;
        while ((ch = fgetc(triples)) != EOF && ch != '\n') {
            if (length >= (int)sizeof(line) - 1 || !ch)
                reject("invalid manifest line %u", root_count + 1);
            line[length++] = (char)ch;
        }
        if (ch == EOF && length == 0) break;
        line[length] = 0;
        char *p = line;
        int a = read_code(&p);
        if (*p != ' ' && *p != '\t') reject("invalid manifest line %u", root_count + 1);
        int b = read_code(&p);
        if (*p != ' ' && *p != '\t') reject("invalid manifest line %u", root_count + 1);
        int c = read_code(&p);
        while (*p == ' ' || *p == '\t' || *p == '\r') ++p;
        if (a < 0 || b < 0 || c < 0 || *p) reject("invalid manifest line %u", root_count + 1);
        if (seen[a][b][c]) reject("duplicate manifest triple on line %u", root_count + 1);
        seen[a][b][c] = true;
        ++root_count;
        current_codes[1] = a; current_codes[2] = b; current_codes[3] = c;
        reading_root = true;
        if (install_seed()) {
            visit();
        } else {
            ++nodes;
            if (token() != INVALID_SEED) reject("invalid seed needs word %d", INVALID_SEED);
            ++bad_seeds;
        }
        reading_root = false;
    }
    if (ferror(triples) || fclose(triples)) reject("manifest read failed");
    if (!root_count) reject("empty manifest");
    if (byte_from_stream() != EOF) reject("trailing bytes after final seed");
    if (fclose(stream)) reject("certificate close failed");
    printf("%s n=%d box=%dx%d orient=255 color=%d seeds=%u invalid=%u "
           "nodes=%" PRIu64 " pivots=%" PRIu64 " closed=%" PRIu64
           " dead=%" PRIu64 " solutions=%" PRIu64 "\n",
           solutions ? "ACCEPTED-WITH-SOLUTIONS" : "ACCEPTED-NO-TILING",
           n, h, w, color, root_count, bad_seeds, nodes, pivots, closures, dead, solutions);
    return solutions ? 3 : 0;
}
