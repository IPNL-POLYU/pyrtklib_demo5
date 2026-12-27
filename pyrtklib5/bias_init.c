/* demo5 only initializes its private bias lookup when a DCB file is read.
 * Initialize it at module import too, without touching the vendored source. */
#include "preceph.c"

void pyrtklib5_init_bias_table(void)
{
    init_bias_ix();
}
