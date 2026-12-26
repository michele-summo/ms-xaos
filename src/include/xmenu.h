#ifndef XMENU_H
#define XMENU_H
#include "xio.h"
#include "config.h"

struct uih_context;
typedef union {
    char *dstring;
    int dint;
    number_t number;
    number_t dcoord[2];
    xio_path dpath;
    void *dummy;
} dialogparam;
typedef struct dialog {
    const char *question;
    int type;
    int defint;
    const char *defstr;
    number_t deffloat;
    number_t deffloat2;
    /* A rule across the dialog above this field, setting it and the ones
     * after it apart as a group. The dialog's alone: it takes no parameter,
     * so the fields keep their places in the command. */
    int separated;
    /* Shown only while the choice that many fields before it holds entry
     * shownat -- the radius of a group, which says something only in smooth.
     * Nought, as every field is unless told, is always shown. Hidden or not,
     * the field keeps its place in the command and its value. */
    int shownwith;
    int shownat;
    /* Under this field, an angle, the View dialog's tools for it: turning it
     * by slices of a full turn, and centering the coordinate that many fields
     * before it on an axis of the picture as the angle turns it. They only
     * fill in the two fields, and take no parameter, as a rule takes none.
     * Nought, as every field is unless told, has no tools. */
    int viewtools;
    /* A title on the rule above this field, naming what the fields from here
     * on are for. The dialog's alone, as the rule is. NULL has none. */
    const char *heading;
    /* The dialog goes on in a new column, beside what came before, from
     * this field down. The dialog's alone, as the rule is: the fields keep
     * their places in the command. A rule at the head of a column is left
     * out, a heading kept. */
    int column;
    /* Beside OK, a button opening Help -> User formula reference at one of
     * its tabs, for a dialog whose fields name what the reference shows: the
     * tab, counted from one, as formula_help_tab counts it from nought. The
     * dialog's alone, set on its first field, as the rule is: it takes no
     * parameter. Nought, as every field is unless told, has none. */
    int reference;
    /* For a field that names a file, the kinds its "..." button lists, as
     * "*.png *.jpg". The dialog's alone. NULL lists what XaoS saves. */
    const char *kinds;
} menudialog;

typedef char *(*tokenfunc)(struct uih_context *c);
#define DIALOG_INT 1
#define DIALOG_FLOAT 2
#define DIALOG_STRING 3
#define DIALOG_KEYSTRING 4
#define DIALOG_IFILE 5
#define DIALOG_OFILE 6
#define DIALOG_CHOICE 7
#define DIALOG_ONOFF 8
#define DIALOG_COORD 9
#define DIALOG_PALSLIDER 10
#define DIALOG_PALPICKER 11
#define DIALOG_IFILES 12
#define DIALOG_LIST 13
#define DIALOG_CUSTOM 99

#define DIALOGIFILE(question, filename)                                        \
    {                                                                          \
        question, DIALOG_IFILE, 0, filename                                    \
    }
#define DIALOGOFILE(question, filename)                                        \
    {                                                                          \
        question, DIALOG_OFILE, 0, filename                                    \
    }
#define DIALOGSTR(question, default)                                           \
    {                                                                          \
        question, DIALOG_STRING, 0, default                                    \
    }
#define DIALOGKEYSTR(question, default)                                        \
    {                                                                          \
        question, DIALOG_KEYSTRING, 0, default                                 \
    }
#define DIALOGINT(question, default)                                           \
    {                                                                          \
        question, DIALOG_INT, default                                          \
    }
#define DIALOGONOFF(question, default)                                         \
    {                                                                          \
        question, DIALOG_ONOFF, default                                        \
    }
#define DIALOGFLOAT(question, default)                                         \
    {                                                                          \
        question, DIALOG_FLOAT, 0, NULL, default                               \
    }
#define DIALOGCHOICE(question, table, default)                                 \
    {                                                                          \
        question, DIALOG_CHOICE, default, (const char *)table                  \
    }
#define DIALOGCOORD(question, default1, default2)                              \
    {                                                                          \
        question, DIALOG_COORD, 0, NULL, default1, default2                    \
    }
#define DIALOGPALSLIDER(question, default)                                     \
    {                                                                          \
        question, DIALOG_SLIDER, default                                       \
    }
#define DIALOGIFILES(question, filenames)                                      \
    {                                                                          \
        question, DIALOG_IFILES, 0, filenames                                  \
    }
#define DIALOGLIST(question, default)                                          \
    {                                                                          \
        question, DIALOG_LIST, 0, default                                      \
    }

#define DIALOGIFILE_I(_question, _filename)                                    \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_IFILE;                 \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _filename;                  \
    menudialogs_i18n[no_menudialogs_i18n].deffloat = 0;                        \
    menudialogs_i18n[no_menudialogs_i18n].deffloat2 = 0;                       \
    ++no_menudialogs_i18n;

#define DIALOGOFILE_I(_question, _filename)                                    \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_OFILE;                 \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _filename;                  \
    ++no_menudialogs_i18n;

#define DIALOGKEYSTR_I(_question, _default)                                    \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_KEYSTRING;             \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGSTR_I(_question, _default)                                       \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_STRING;                \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGINT_I(_question, _default)                                       \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_INT;                   \
    menudialogs_i18n[no_menudialogs_i18n].defint = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGONOFF_I(_question, _default)                                     \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_ONOFF;                 \
    menudialogs_i18n[no_menudialogs_i18n].defint = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGFLOAT_I(_question, _default)                                     \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_FLOAT;                 \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = NULL;                       \
    menudialogs_i18n[no_menudialogs_i18n].deffloat = _default;                 \
    ++no_menudialogs_i18n;

#define DIALOGCHOICE_I(_question, _table, _default)                            \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_CHOICE;                \
    menudialogs_i18n[no_menudialogs_i18n].defint = _default;                   \
    menudialogs_i18n[no_menudialogs_i18n].defstr = (const char *)_table;       \
    ++no_menudialogs_i18n;

#define DIALOGCOORD_I(_question, _default1, _default2)                         \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_COORD;                 \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = NULL;                       \
    menudialogs_i18n[no_menudialogs_i18n].deffloat = _default1;                \
    menudialogs_i18n[no_menudialogs_i18n].deffloat2 = _default2;               \
    ++no_menudialogs_i18n;

#define DIALOGPALSLIDER_I(_question, _default)                                 \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_PALSLIDER;             \
    menudialogs_i18n[no_menudialogs_i18n].defint = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGPALPICKER_I(_question, _default)                                 \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_PALPICKER;             \
    menudialogs_i18n[no_menudialogs_i18n].defint = _default;                   \
    ++no_menudialogs_i18n;

#define DIALOGIFILES_I(_question, _filenames)                                  \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_IFILES;                \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _filenames;                 \
    ++no_menudialogs_i18n;

#define DIALOGLIST_I(_question, _default)                                      \
    menudialogs_i18n[no_menudialogs_i18n].question = _question;                \
    menudialogs_i18n[no_menudialogs_i18n].type = DIALOG_LIST;                  \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = _default;                   \
    ++no_menudialogs_i18n;

/* The field defined next shown only while the choice _back fields before it
 * holds entry _at; see menudialog's shownwith. */
#define DIALOGWHEN_I(_back, _at)                                               \
    menudialogs_i18n[no_menudialogs_i18n].shownwith = _back;                   \
    menudialogs_i18n[no_menudialogs_i18n].shownat = _at;

/* A rule above the field defined next; see menudialog's separated. */
#define DIALOGRULE_I()                                                             menudialogs_i18n[no_menudialogs_i18n].separated = 1;

/* And a rule with a title on it; see menudialog's heading. */
#define DIALOGHEADING_I(_heading)                                              \
    menudialogs_i18n[no_menudialogs_i18n].separated = 1;                       \
    menudialogs_i18n[no_menudialogs_i18n].heading = _heading;

/* A new column from the field defined next; see menudialog's column. */
#define DIALOGCOLUMN_I() menudialogs_i18n[no_menudialogs_i18n].column = 1;

/* The View dialog's tools under the angle defined next, the center being
 * _back fields before it; see menudialog's viewtools. */
#define DIALOGVIEWTOOLS_I(_back)                                               \
    menudialogs_i18n[no_menudialogs_i18n].viewtools = _back;

/* The reference button, at tab _tab counted from one, on the dialog whose
 * first field is defined next; see menudialog's reference. */
#define DIALOGREFERENCE_I(_tab)                                                \
    menudialogs_i18n[no_menudialogs_i18n].reference = _tab;

/* The kinds of file the field defined next is chosen among; see menudialog's
 * kinds. */
#define DIALOGKINDS_I(_kinds)                                                  \
    menudialogs_i18n[no_menudialogs_i18n].kinds = _kinds;

#define NULL_I()                                                               \
    menudialogs_i18n[no_menudialogs_i18n].question = NULL;                     \
    menudialogs_i18n[no_menudialogs_i18n].type = 0;                            \
    menudialogs_i18n[no_menudialogs_i18n].defint = 0;                          \
    menudialogs_i18n[no_menudialogs_i18n].defstr = NULL;                       \
    menudialogs_i18n[no_menudialogs_i18n].deffloat = 0;                        \
    menudialogs_i18n[no_menudialogs_i18n].deffloat2 = 0;                       \
    ++no_menudialogs_i18n;

typedef struct menuitem {
    const char *menuname;
    const char *key;
    const char *name;
    const char *shortname;
    int type;
    int flags;
    void (*function)(void);
    int iparam;
    const void *pparam;
    int (*control)(void);
    const menudialog *(*dialog)(struct uih_context *);
} menuitem;

#define MENU_NOPARAM 1
#define MENU_SUBMENU 2
#define MENU_INT 3
#define MENU_STRING 4
#define MENU_DIALOG 6
#define MENU_CUSTOMDIALOG 7
#define MENU_SEPARATOR 8

/* Definitions for static menuitems. These items cannot be internationalized. */

#define SUBMENU(menuname, key, name, param)                                    \
    {                                                                          \
        menuname, key, name, param, MENU_SUBMENU, 0, NULL, 0, NULL, NULL, NULL \
    }

#define MENUCDIALOG(menuname, key, name, shortname, flags, function, param)     \
{                                                                               \
       menuname, key, name, shortname, MENU_CUSTOMDIALOG, flags,                \
        (void (*)(void))function, 0, NULL, NULL,                                \
       (const menudialog *(*)(struct uih_context *))param                       \
}
/* As MENUCDIALOG, with a control function, so the item is checkable: pass
 * MENUFLAG_RADIO or MENUFLAG_CHECKBOX in flags for it to be ticked. */
#define MENUCDIALOGCB(menuname, key, name, shortname, flags, function,         \
                     control, param)                                           \
{                                                                               \
       menuname, key, name, shortname, MENU_CUSTOMDIALOG, flags,                \
        (void (*)(void))function, 0, NULL, (int (*)(void))control,              \
       (const menudialog *(*)(struct uih_context *))param                       \
}
/* Definitions for internationalized menus. All of them must be defined
dynamically because TR() cannot be used within a static
variable. Usage (example):

SUBMENU_I("file", "q", "Quit", "quitmenu")

See ui/ui.c, ui_registermenus_i18n() for further details. */

#define MENUNOP_I(_menuname, _key, _name, _shortname, _flags, _function)       \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_NOPARAM;                     \
    menuitems_i18n[no_menuitems_i18n].flags = _flags;                          \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    ++no_menuitems_i18n;

#define MENUNOPCB_I(_menuname, _key, _name, _shortname, _flags, _function,     \
                    _checkbutton)                                              \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_NOPARAM;                     \
    menuitems_i18n[no_menuitems_i18n].flags = (_flags) | MENUFLAG_CHECKBOX;    \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    menuitems_i18n[no_menuitems_i18n].control = (int (*)(void))_checkbutton;   \
    ++no_menuitems_i18n;

#define MENUINT_I(_menuname, _key, _name, _shortname, _flags, _function,       \
                  _param)                                                      \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_INT;                         \
    menuitems_i18n[no_menuitems_i18n].flags = _flags;                          \
    menuitems_i18n[no_menuitems_i18n].iparam = _param;                         \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    ++no_menuitems_i18n;

#define MENUINTRB_I(_menuname, _key, _name, _shortname, _flags, _function,     \
                    _param, _checkbutton)                                      \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_INT;                         \
    menuitems_i18n[no_menuitems_i18n].flags = (_flags) | MENUFLAG_RADIO;       \
    menuitems_i18n[no_menuitems_i18n].iparam = _param;                         \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    menuitems_i18n[no_menuitems_i18n].control = (int (*)(void))_checkbutton;   \
    ++no_menuitems_i18n;

#define SUBMENU_I(_menuname, _key, _name, _param)                              \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _param;                      \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_SUBMENU;                     \
    menuitems_i18n[no_menuitems_i18n].flags = 0;                               \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].function = NULL;                         \
    ++no_menuitems_i18n;

#define MENUDIALOG_I(_menuname, _key, _name, _shortname, _flags, _function,    \
                     _param)                                                   \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_DIALOG;                      \
    menuitems_i18n[no_menuitems_i18n].flags = _flags;                          \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = (const void *)_param;           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    ++no_menuitems_i18n;

#define MENUDIALOGCB_I(_menuname, _key, _name, _shortname, _flags, _function,  \
                       _param, _check)                                         \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_DIALOG;                      \
    menuitems_i18n[no_menuitems_i18n].flags = (_flags) | MENUFLAG_CHECKBOX;    \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = (const void *)_param;           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    menuitems_i18n[no_menuitems_i18n].control = (int (*)(void))_check;         \
    ++no_menuitems_i18n;

#define MENUCDIALOG_I(_menuname, _key, _name, _shortname, _flags, _function,   \
                      _param)                                                  \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_CUSTOMDIALOG;                \
    menuitems_i18n[no_menuitems_i18n].flags = _flags;                          \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].control = NULL;                          \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    menuitems_i18n[no_menuitems_i18n].dialog =                                 \
        (const menudialog *(*)(struct uih_context *))_param;                   \
    ++no_menuitems_i18n;

#define MENUCDIALOGCB_I(_menuname, _key, _name, _shortname, _flags, _function, \
                        _param, _check)                                        \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_CUSTOMDIALOG;                \
    menuitems_i18n[no_menuitems_i18n].flags = (_flags) | MENUFLAG_CHECKBOX;    \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = (const void *)_param;           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    menuitems_i18n[no_menuitems_i18n].control = (int (*)(void))_check;         \
    menuitems_i18n[no_menuitems_i18n].dialog =                                 \
        (const menudialog *(*)(struct uih_context *))_param;                   \
    ++no_menuitems_i18n;

#define MENUSEPARATOR_I(_menuname)                                             \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = NULL;                        \
    menuitems_i18n[no_menuitems_i18n].key = 0;                                 \
    menuitems_i18n[no_menuitems_i18n].type = MENU_SEPARATOR;                   \
    menuitems_i18n[no_menuitems_i18n].flags = 0;                               \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = "";                               \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].function = NULL;                         \
    ++no_menuitems_i18n;

#define SUBMENUNOOPT_I(_menuname, _key, _name, _param)                         \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _param;                      \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_SUBMENU;                     \
    menuitems_i18n[no_menuitems_i18n].flags = MENUFLAG_NOOPTION;               \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = NULL;                           \
    menuitems_i18n[no_menuitems_i18n].function = NULL;                         \
    ++no_menuitems_i18n;

#define MENUSTRING_I(_menuname, _key, _name, _shortname, _flags, _function,    \
                     _param)                                                   \
    menuitems_i18n[no_menuitems_i18n].menuname = _menuname;                    \
    menuitems_i18n[no_menuitems_i18n].shortname = _shortname;                  \
    menuitems_i18n[no_menuitems_i18n].key = _key;                              \
    menuitems_i18n[no_menuitems_i18n].type = MENU_STRING;                      \
    menuitems_i18n[no_menuitems_i18n].flags = _flags;                          \
    menuitems_i18n[no_menuitems_i18n].iparam = 0;                              \
    menuitems_i18n[no_menuitems_i18n].name = _name;                            \
    menuitems_i18n[no_menuitems_i18n].pparam = (const void *)_param;           \
    menuitems_i18n[no_menuitems_i18n].function = (void (*)(void))_function;    \
    ++no_menuitems_i18n;

/* End of i18n definitions. */

#define MENUFLAG_CHECKBOX 1
#define MENUFLAG_RADIO 2
#define MENUFLAG_INTERRUPT 4
#define MENUFLAG_INCALC 8
#define MENUFLAG_NOMENU 16
#define MENUFLAG_NOOPTION 32
#define MENUFLAG_NOPLAY 64
#define MENUFLAG_ATSTARTUP 128
#define MENUFLAG_DIALOGATDISABLE 256
/* Undo and redo: the item moves along the undo history, and the history does
 * not record the picture round it as it does round any other command. */
#define MENUFLAG_NOUNDO 512

#define NITEMS(n) (sizeof(n) / sizeof(menuitem))
#define menu_getdialog(context, m)                                             \
    ((m)->type == MENU_DIALOG ? (const menudialog *)(m)->pparam                \
                              : (m)->dialog(context))

void menu_add(const menuitem *item, int n);
const menuitem *menu_findkey(const char *key, const char *root);
const menuitem *menu_findcommand(const char *name);
const menuitem *menu_item(const char *menu, int n);
void menu_delete(const menuitem *items, int n);
int menu_enabled(const menuitem *item, struct uih_context *c);
void menu_activate(const menuitem *item, struct uih_context *c, dialogparam *d);
const menuitem *
menu_genernumbered(int n, const char *menuname, const char *const *const names,
                   const char *keys, int type, int flags,
                   void (*fint)(struct uih_context *context, int),
                   int (*cint)(struct uih_context *context, int),
                   const char *prefix);

/* As menu_genernumbered, but the entries from split onwards are put in
 * submenu instead of menuname. See the definition for why it is one call and
 * not two. */
const menuitem *
menu_genernumberedsplit(int n, const char *menuname, int split,
                        const char *submenu, const char *const *const names,
                        const char *keys, int type, int flags,
                        void (*function)(struct uih_context *context, int),
                        int (*control)(struct uih_context *context, int),
                        const char *prefix);
/* Removes and frees the block menu_genernumbered made with this prefix; the
 * block knows its own length. */
void menu_delnumbered(const char *name);
void menu_addqueue(const menuitem *item, dialogparam *d);
const menuitem *menu_delqueue(dialogparam **d);
void menu_destroydialog(const menuitem *item, dialogparam *d,
                        struct uih_context *uih);
int menu_havedialog(const menuitem *item, struct uih_context *c);
int menu_available(const menuitem *item, const char *root);
const char *menu_processcommand(struct uih_context *uih, tokenfunc f,
                                int scheme, int mask, const char *root);
void menu_printhelp(void);

number_t menu_getfloat(const char *s, const char **error);
const char *menu_fillparam(struct uih_context *uih, tokenfunc f,
                           const menudialog *d, dialogparam *p);
int menu_processargs(int n, int argc, char **argv);
void menu_forall(struct uih_context *c,
                 void (*callback)(struct uih_context *c, const menuitem *item));
#endif
