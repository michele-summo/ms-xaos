#ifndef IUTIL_H
#define IUTIL_H
#include "xio.h"
#include "config.h"
struct image;

/* alpha: the byte beside the colour is how much of it there is, and the file
 * keeps it. */
const char *writeimage(xio_constpath filename, const struct image *image,
                       xio_file xpf_data, int alpha = 0);
/* What trapimage.h asks for to read a picture. */
int decodetrapimage(const unsigned char *bytes, size_t nbytes, int longest,
                    int *width, int *height, unsigned char **rgba);
const char* readpng(xio_constpath filename);
void XaoS_srandom(unsigned int x);
long int XaoS_random(void);
char *mystrdup(const char *);

number_t xstrtonum(const char *s, char **sp);
const char *xnumtostr(char *buf, int size, number_t number, int digits);
#endif
