#include <cstdlib>
#include <cstring>

#include "undo.h"

/* The states after the current one, which a new step makes unreachable. */
static void cut_redo(struct undo_history *h)
{
    while (h->count > h->current + 1)
        free(h->states[--h->count]);
}

/* Takes out the line that says when a position was made. It says nothing of
 * the picture, and one picture recorded in two different seconds would be two
 * states: a step that undoes nothing. */
static void drop_date(char *state)
{
    static const char date[] = "\n;Created: ";
    char *line = strstr(state, date);
    if (line == NULL)
        return;
    const char *next = strchr(line + 1, '\n');
    if (next != NULL)
        memmove(line, next, strlen(next) + 1);
}

int undo_record(struct undo_history *h, char *state)
{
    drop_date(state);
    if (h->count && !strcmp(state, h->states[h->current])) {
        free(state);
        return 0;
    }
    if (h->count) {
        cut_redo(h);
        if (h->count == UNDOLEVEL) {
            free(h->states[0]);
            memmove(h->states, h->states + 1,
                    (UNDOLEVEL - 1) * sizeof(h->states[0]));
            h->count--;
        }
    }
    h->states[h->count] = state;
    h->current = h->count++;
    return 1;
}

const char *undo_back(struct undo_history *h)
{
    if (!h->count || h->current == 0)
        return NULL;
    return h->states[--h->current];
}

const char *undo_forward(struct undo_history *h)
{
    if (!undo_canredo(h))
        return NULL;
    return h->states[++h->current];
}

int undo_canredo(const struct undo_history *h)
{
    return h->count && h->current < h->count - 1;
}

void undo_clear(struct undo_history *h)
{
    while (h->count)
        free(h->states[--h->count]);
    h->current = 0;
}
