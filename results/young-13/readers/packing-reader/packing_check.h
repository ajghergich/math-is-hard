/* Included after the geometry and reversible insertion routines of the
 * independent C reader. No producer code or producer data are used. */
static void verify_packing(void) {
    unsigned side = token();
    if (side > 1) reject("invalid packing side");
    const int item_count = side ? move_count : area;
    const int already = side ? placement_count : cell_count;
    unsigned groups = token();
    if (groups + (unsigned)already >= (unsigned)n) reject("packing bound too weak");
    bool eligible[MAX_MOVES] = {false};
    uint64_t images[MAX_MOVES][3];
    for (int k = 0; k < item_count; ++k) {
        if (side ? selected_move[k] : selected_cell[k]) continue;
        Added addition = {.count = 0};
        bool fits = side ? add_move_images(k, -1, &addition) : add_cell_images(k, &addition);
        if (fits) {
            eligible[k] = true;
            memset(images[k], 0, sizeof(images[k]));
            for (int i = 0; i < addition.count; ++i) {
                unsigned b = addition.at[i];
                images[k][b / 64] |= UINT64_C(1) << (b % 64);
            }
        }
        undo(&addition);
    }
    int previous[MAX_MOVES];
    for (unsigned k = 0; k < groups; ++k) {
        unsigned length = token();
        if (length < 1 || length > (unsigned)item_count) reject("invalid packing group length");
        for (unsigned i = 0; i < length; ++i) {
            unsigned item = token();
            if (item >= (unsigned)item_count || !eligible[item]) reject("bad or repeated packing item");
            eligible[item] = false;
            for (unsigned j = 0; j < i; ++j) {
                const uint64_t *a = images[previous[j]], *b = images[item];
                if (!((a[0] & b[0]) | (a[1] & b[1]) | (a[2] & b[2])))
                    reject("packing group contains a compatible pair");
            }
            previous[i] = (int)item;
        }
    }
    for (int k = 0; k < item_count; ++k) {
        if (eligible[k]) reject("packing proof omits an eligible item");
    }
}
