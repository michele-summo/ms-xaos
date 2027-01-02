/* The register of the pictures orbits are trapped by; see trapimage.h. */

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "config.h"
#include "filter.h"
#include "trapimage.h"

trapimage_decoder trapimage_decode = NULL;
double trapimage_scale = 1;

/* Pointers, so that one handed out stays where it is as others come in. */
static struct trapimage **images = NULL;
static int nimages = 0;

/* The drawings at the sizes they are looked at. */
struct drawn {
    struct trapimage image;
    int number, longest, used;
    struct drawn *next;
};
static struct drawn *drawings = NULL;

/* FNV-1a, sixty-four bits: it names files, and guards nothing. */
static void hash_of(const unsigned char *bytes, size_t nbytes, char hash[17])
{
    uint64_t h = 14695981039346656037ULL;
    for (size_t i = 0; i < nbytes; i++)
        h = (h ^ bytes[i]) * 1099511628211ULL;
    snprintf(hash, 17, "%08x%08x", (unsigned int)(h >> 32), (unsigned int)h);
}

const struct trapimage *trapimage_get(int number)
{
    return number > 0 && number <= nimages ? images[number - 1] : NULL;
}

int trapimage_find(const char *hash)
{
    for (int i = 0; i < nimages; i++)
        if (!strcmp(images[i]->hash, hash))
            return i + 1;
    return 0;
}

int trapimage_add(const unsigned char *bytes, size_t nbytes, const char *name,
                  const char **error)
{
    char hash[17];
    if (nbytes == 0 || nbytes > TRAPIMAGE_FILE_LARGEST) {
        *error = QT_TRANSLATE_NOOP("Error", "The image file is empty or too "
                                            "large");
        return 0;
    }
    hash_of(bytes, nbytes, hash);
    int number = trapimage_find(hash);
    if (number)
        return number;
    struct trapimage *t = (struct trapimage *)calloc(1, sizeof(*t));
    struct trapimage **grown = (struct trapimage **)realloc(
        images, (nimages + 1) * sizeof(*images));
    if (grown != NULL)
        images = grown;
    if (t != NULL)
        t->bytes = (unsigned char *)malloc(nbytes);
    if (t == NULL || grown == NULL || t->bytes == NULL) {
        free(t);
        *error = QT_TRANSLATE_NOOP("Error", "Not enough memory for the image");
        return 0;
    }
    const int kind =
        trapimage_decode == NULL
            ? 0
            : trapimage_decode(bytes, nbytes, 0, &t->width, &t->height,
                               &t->rgba);
    if (!kind || t->width < 1 || t->height < 1) {
        free(t->bytes);
        free(t);
        *error = QT_TRANSLATE_NOOP("Error", "The file is not an image that "
                                            "can be read");
        return 0;
    }
    t->across = t->width;
    t->down = t->height;
    t->drawing = kind == 2;
    memcpy(t->bytes, bytes, nbytes);
    t->nbytes = nbytes;
    memcpy(t->hash, hash, sizeof(hash));
    trapimage_safe_name(name, t->name, sizeof(t->name));
    images[nimages++] = t;
    return nimages;
}

const struct trapimage *trapimage_pixels(int number, int longest)
{
    const struct trapimage *t = trapimage_get(number);
    if (t == NULL || !t->drawing)
        return t;
    const double side = longest * trapimage_scale + 0.5;
    longest = !(side > TRAPIMAGE_DRAWN_LEAST) ? TRAPIMAGE_DRAWN_LEAST
              : side > TRAPIMAGE_DRAWN_MOST   ? TRAPIMAGE_DRAWN_MOST
                                              : (int)side;
    for (struct drawn *d = drawings; d != NULL; d = d->next)
        if (d->number == number && d->longest == longest) {
            d->used = 2;
            return &d->image;
        }
    struct drawn *d = (struct drawn *)calloc(1, sizeof(*d));
    if (d == NULL)
        return t;
    d->image = *t;
    if (!trapimage_decode(t->bytes, t->nbytes, longest, &d->image.width,
                          &d->image.height, &d->image.rgba)) {
        /* no room for one that large: the size it came with */
        free(d);
        return t;
    }
    d->number = number;
    d->longest = longest;
    d->used = 2;
    d->next = drawings;
    drawings = d;
    return &d->image;
}

void trapimage_sweep(void)
{
    for (struct drawn **at = &drawings; *at != NULL;) {
        struct drawn *d = *at;
        if (d->used) {
            d->used--;
            at = &d->next;
            continue;
        }
        *at = d->next;
        free(d->image.rgba);
        free(d);
    }
}

int trapimage_path_safe(const char *path)
{
    if (*path == 0 || *path == '/' || *path == '\\')
        return 0;
    for (const char *c = path; *c; c++) {
        /* a drive or a stream of Windows, a protocol; and what no file name
         * should have */
        if (*c == ':' || (unsigned char)*c < 32)
            return 0;
        const int starts = c == path || c[-1] == '/' || c[-1] == '\\';
        if (starts && c[0] == '.' && c[1] == '.' &&
            (c[2] == 0 || c[2] == '/' || c[2] == '\\'))
            return 0;
    }
    return 1;
}

void trapimage_safe_name(const char *name, char *safe, size_t room)
{
    size_t n = 0, length = strlen(name);
    /* the end of a long one, where the extension is */
    if (length > room - 1)
        name += length - (room - 1);
    for (; *name && n < room - 1; name++) {
        const char c = *name;
        const int plain = (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') ||
                          (c >= '0' && c <= '9') || c == '-' || c == '_' ||
                          (c == '.' && n > 0);
        safe[n++] = plain ? c : '_';
    }
    if (n == 0)
        safe[n++] = '_';
    safe[n] = 0;
}

int trapimage_asked(const char *text, int current)
{
    const struct trapimage *t = trapimage_get(current);
    if (*text == 0)
        return t == NULL ? TRAPIMAGE_KEEP : TRAPIMAGE_NONE;
    return t != NULL && !strcmp(text, t->name) ? TRAPIMAGE_KEEP
                                               : TRAPIMAGE_OPEN;
}

static const char digits64[] =
    "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

char *trapimage_base64(const unsigned char *bytes, size_t nbytes)
{
    char *text = (char *)malloc((nbytes + 2) / 3 * 4 + 1), *t = text;
    if (text == NULL)
        return NULL;
    for (size_t i = 0; i < nbytes; i += 3) {
        const size_t left = nbytes - i;
        const unsigned int three = (unsigned int)bytes[i] << 16 |
                                   (left > 1 ? bytes[i + 1] : 0) << 8 |
                                   (left > 2 ? bytes[i + 2] : 0);
        *t++ = digits64[three >> 18];
        *t++ = digits64[three >> 12 & 63];
        *t++ = left > 1 ? digits64[three >> 6 & 63] : '=';
        *t++ = left > 2 ? digits64[three & 63] : '=';
    }
    *t = 0;
    return text;
}

unsigned char *trapimage_unbase64(const char *text, size_t *nbytes)
{
    const size_t length = strlen(text);
    unsigned char *bytes = (unsigned char *)malloc(length / 4 * 3 + 3);
    size_t n = 0;
    unsigned int held = 0, bits = 0, padding = 0;
    if (bytes == NULL)
        return NULL;
    for (size_t i = 0; i < length; i++) {
        const char *d = strchr(digits64, text[i]);
        if (text[i] == '=') {
            padding++;
            continue;
        }
        if (d == NULL || padding) {
            free(bytes);
            return NULL;
        }
        held = held << 6 | (unsigned int)(d - digits64);
        bits += 6;
        if (bits >= 8) {
            bits -= 8;
            bytes[n++] = (unsigned char)(held >> bits);
            held &= (1U << bits) - 1;
        }
    }
    if (length % 4 || padding > 2) {
        free(bytes);
        return NULL;
    }
    *nbytes = n;
    return bytes;
}
