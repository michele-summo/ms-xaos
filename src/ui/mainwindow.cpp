#include <QtWidgets>
#include <cassert>
#include <cmath>
#include <QTimer>
#include <iostream>

#include "juliawindow.h"
#include "layerpanel.h"
#include "mainwindow.h"
#include "fractalwidget.h"
#include "customdialog.h"
#include "formulahelp.h"
#include "formulaedit.h"

#include "ui.h"
#include "ui_helper.h"
#include "timers.h"
#include "i18n.h"
#include "misc-f.h"
#include "xerror.h"
#include "filter.h"
#include "xthread.h"

#ifdef __EMSCRIPTEN__
#include <emscripten/val.h>
#include <iostream>
#include <stdlib.h>
#include <ctype.h>
#endif

void MainWindow::printSpeed()
{
    int c = 0;
    int x, y = 0;
    int linesize = uih->image->bytesperpixel * uih->image->height;
    int size = linesize * uih->image->height;
    showStatus("Preparing for speedtest");
    uih->passfunc = NULL;
    tl_sleep(1000000);
    for (c = 0; c < 5; c++)
        widget->repaint();
    QCoreApplication::processEvents(QEventLoop::AllEvents);
    showStatus("Measuring display speed");
    tl_sleep(1000000);
    tl_update_time();
    tl_reset_timer(maintimer);
    c = 0;
    while (tl_lookup_timer(maintimer) < 5000000) {
        widget->repaint();
        QCoreApplication::processEvents(QEventLoop::AllEvents);
        tl_update_time();
        c++;
    }
    x_message("Driver speed: %g FPS (%.4f MBPS)", c / 5.0,
              c * (double)size / 5.0 / 1024 / 1024);

    showStatus("Measuring memcpy speed");
    for (c = 0; c < 5; c++) {
        for (x = 0; x < uih->image->height; x++)
            memcpy(uih->image->currlines[y], uih->image->oldlines[y], linesize);
    }
    tl_update_time();
    tl_reset_timer(maintimer);
    c = 0;
    while (tl_lookup_timer(maintimer) < 5000000) {
        for (x = 0; x < uih->image->height; x++)
            memcpy(uih->image->currlines[y], uih->image->oldlines[y], linesize);
        tl_update_time(), c++;
    }
    x_message("Memcpy speed: %g FPS (%.4f MBPS)", c / 5.0,
              c * (double)size / 5.0 / 1024 / 1024);

    showStatus("Measuring missaligned memcpy speed");
    tl_update_time();
    tl_reset_timer(maintimer);
    c = 0;
    while (tl_lookup_timer(maintimer) < 5000000) {
        for (x = 0; x < uih->image->height; x++)
            memcpy(uih->image->currlines[y] + 1, uih->image->oldlines[y] + 2,
                   linesize - 2);
        tl_update_time(), c++;
    }
    x_message("Missaligned memcpy speed: %g FPS (%.4f MBPS)", c / 5.0,
              c * (double)size / 5.0 / 1024 / 1024);

    showStatus("Measuring size6 memcpy speed");
    tl_update_time();
    tl_reset_timer(maintimer);
    c = 0;
    while (tl_lookup_timer(maintimer) < 5000000) {
        int x, y;
        for (y = 0; y < uih->image->height; y++)
            for (x = 0; x < linesize - 6; x += 6) {
                memcpy(uih->image->currlines[y] + x,
                       uih->image->oldlines[y] + x, 6);
            }
        tl_update_time(), c++;
    }
    x_message("Size 6 memcpy speed: %g FPS (%.4f MBPS)", c / 5.0,
              c * (double)size / 5.0 / 1024 / 1024);

    widget->repaint();
    showStatus("Measuring calculation speed");
    speed_test(uih->fcontext, uih->image);
    showStatus("Measuring new image calculation loop");
    uih_prepare_image(uih);
    tl_update_time();
    tl_reset_timer(maintimer);
    for (c = 0; c < 5; c++)
        uih_newimage(uih), uih->fcontext->version++, uih_prepare_image(uih);
    widget->repaint();
    x_message("New image caluclation took %g seconds (%.2g fps)",
              tl_lookup_timer(maintimer) / 5.0 / 1000000.0,
              5000000.0 / tl_lookup_timer(maintimer));
    tl_update_time();
    for (c = 0; c < 5; c++)
        uih_animate_image(uih), uih_prepare_image(uih), c++;
    c = 0;
    tl_update_time();
    tl_reset_timer(maintimer);
    showStatus("Measuring zooming algorithm loop");
    while (tl_lookup_timer(maintimer) < 5000000)
        uih_animate_image(uih), uih_prepare_image(uih), tl_update_time(), c++;
    x_message("Approximation loop speed: %g FPS", c / 5.0);
    ui_quit(0);
}

void MainWindow::menuActivate(const menuitem *item, dialogparam *d)
{
    if (item == NULL)
        return;
    if (item->type == MENU_SUBMENU) {
        popupMenu(item->shortname);
        return;
    } else {
        if (menu_havedialog(item, uih) && d == NULL) {
            showDialog(item->shortname);
            return;
        }
        if (uih->incalculation && !(item->flags & MENUFLAG_INCALC)) {
            menu_addqueue(item, d);
            if (item->flags & MENUFLAG_INTERRUPT)
                uih_interrupt(uih);
            return;
        }
        if (item->flags & MENUFLAG_CHECKBOX) {
            char s[256];
            uih_updatestatus(uih);
            widget->repaint();
            if (!menu_enabled(item, uih))
                sprintf(s, TR("Message", "Enabling: %s. "), item->name);
            else
                sprintf(s, TR("Message", "Disabling: %s. "), item->name);
            uih_message(uih, s);
        } else
            uih_message(uih, item->name);
        /* A command is a step of the undo history: the picture as it found
         * it, should something have moved since the last step, and as it
         * left it. */
        if (!(item->flags & MENUFLAG_NOUNDO))
            uih_saveundo(uih);
        menu_activate(item, uih, d);
        if (!(item->flags & MENUFLAG_NOUNDO))
            uih_saveundo(uih);
        if (d != NULL)
            menu_destroydialog(item, d, uih);
    }
}

void MainWindow::processQueue()
{
    const menuitem *item;
    dialogparam *d;
    if (uih->incalculation)
        return;
    while ((item = menu_delqueue(&d)) != NULL) {
        menuActivate(item, d);
    }
}

int MainWindow::processKey(int key)
{
    int sym = tolower(key);
    if (sym == ' ') {
        uih->display = 1;
        if (uih->play) {
            if (uih->incalculation) {
                uih_updatestatus(uih);
                widget->repaint();
            } else {
                uih_skipframe(uih);
                showStatus(TR("Message", "Skipping, please wait..."));
            }
        }
    } else {
        char mkey[2];
        mkey[0] = key;
        mkey[1] = 0;
        const menuitem *item;
        item = menu_findkey(mkey, uih->menuroot);
        if (item == NULL) {
            mkey[0] = sym;
            item = menu_findkey(mkey, uih->menuroot);
        }
        if (item != NULL) {
            dialogparam *p = NULL;
            if (menu_havedialog(item, uih)) {
                const menudialog *d = menu_getdialog(uih, item);
                int mousex, mousey;
                mousex = widget->mousePosition().x();
                mousey = widget->mousePosition().y();
                if (d[0].question != NULL && d[1].question == NULL &&
                    d[0].type == DIALOG_COORD) {
                    p = (dialogparam *)malloc(sizeof(dialogparam));
                    uih_screentofractalcoord(uih, mousex, mousey, p->dcoord,
                                             p->dcoord + 1);
                }
            }
            menuActivate(item, p);
        }
    }
    processQueue();
    return 0;
}

#define KEYLEFT 1
#define KEYRIGHT 2
#define KEYUP 4
#define KEYDOWN 8

bool MainWindow::processArrows(int *counter, const char *text, int speed,
                               int keys, int lastkeys, int down, int up,
                               bool tenskip, int min, int max)
{
    static int pid = -1;
    bool changed = false;
    if (tl_lookup_timer(arrowtimer) > 1000000)
        tl_reset_timer(arrowtimer);
    if ((keys & up) && !(lastkeys & up)) {
        (*counter)++;
        tenskip = false;
        changed = true;
        tl_reset_timer(arrowtimer);
    }
    if ((keys & down) && !(lastkeys & down)) {
        (*counter)--;
        tenskip = false;
        changed = true;
        tl_reset_timer(arrowtimer);
    }
    while (tl_lookup_timer(arrowtimer) > speed * FRAMETIME) {
        tl_slowdown_timer(arrowtimer, speed * FRAMETIME);
        if (keys & up) {
            if (tenskip && !(*counter % 10))
                (*counter) += 10;
            else
                (*counter)++;
            changed = true;
        }
        if (keys & down) {
            if (tenskip && !(*counter % 10))
                (*counter) -= 10;
            else
                (*counter)--;
            changed = true;
        }
    }
    if (changed) {
        if (*counter > max)
            *counter = max;
        if (*counter < min)
            *counter = min;
        char str[80];
        sprintf(str, text, *counter);
        uih_rmmessage(uih, pid);
        pid = uih_message(uih, str);
    }
    return changed;
}

#define ROTATESPEEDUP 30

void MainWindow::processEvents(bool wait)
{
    char str[80];
    static int spid;
    QCoreApplication::processEvents(wait ? QEventLoop::WaitForMoreEvents
                                         : QEventLoop::AllEvents);
    static bool dirty = false;
    static int lastkey;
    static int maxiter;

    int mousex = widget->mousePosition().x();
    int mousey = widget->mousePosition().y();
    /* While a rectangle is being dragged the engine must not see the button,
     * or it would zoom continuously underneath the selection. */
    /* The probe and the selection both take the click for themselves; the
     * engine must not also read it as a drag. */
    int buttons = (uih_selectionzoom_active(uih) || uih_palettepick_active(uih))
                      ? 0
                      : mouseButtons();
    int key = keyCombination();
    tl_update_time();
    assert(!((key) & ~(KEYLEFT | KEYRIGHT | KEYUP | KEYDOWN)) &&
           !((buttons) & ~(BUTTON1 | BUTTON2 | BUTTON3)));
    uih_update(uih, mousex, mousey, buttons);
    if (uih->play) {
        processArrows(&uih->letterspersec,
                      TR("Message", "Letters per second %i  "), 2, key, lastkey,
                      KEYLEFT, KEYRIGHT, false, 1, INT_MAX);
        return;
    }
    if (!uih->cycling) {
        if (uih->rotatemode == ROTATE_CONTINUOUS) {
            static int rpid;
            if (key == KEYRIGHT)
                uih->rotationspeed +=
                    ROTATESPEEDUP * tl_lookup_timer(maintimer) / 1000000.0;
            else if (key == KEYLEFT)
                uih->rotationspeed -=
                    ROTATESPEEDUP * tl_lookup_timer(maintimer) / 1000000.0;
            if (key & (KEYLEFT | KEYRIGHT)) {
                uih_rmmessage(uih, rpid);
                sprintf(
                    str,
                    TR("Message", "Rotation speed:%2.2f degrees per second "),
                    (float)uih->rotationspeed);
                rpid = uih_message(uih, str);
            }
            tl_reset_timer(maintimer);
        } else {
            if (!dirty)
                maxiter = uih->fcontext->maxiter;
            if (processArrows(&maxiter, TR("Message", "Iterations: %i   "), 1,
                              key, lastkey, KEYLEFT, KEYRIGHT, false, 1,
                              INT_MAX) ||
                (key & (KEYLEFT | KEYRIGHT))) {
                dirty = true;
                lastkey = key;
                return;
            }
        }
    }
    if (dirty) {
        if (uih->incalculation)
            uih_interrupt(uih);
        else {
            /* a step of the undo history, as the command would be */
            uih_saveundo(uih);
            uih_setmaxiter(uih, maxiter);
            uih_saveundo(uih);
            dirty = false;
        }
    }
    if (uih->cycling) {
        /* The speed moves for as long as an arrow is held, and the whole of
         * it is one step of the undo history. */
        bool held = key & (KEYLEFT | KEYRIGHT),
             washeld = lastkey & (KEYLEFT | KEYRIGHT);
        if (held && !washeld)
            uih_saveundo(uih);
        if (processArrows(&uih->cyclingspeed,
                          TR("Message", "Cycling speed: %i   "), 1, key,
                          lastkey, KEYLEFT, KEYRIGHT, 0, -1000000, INT_MAX)) {
            uih_setcycling(uih, uih->cyclingspeed);
        }
        if (!held && washeld)
            uih_saveundo(uih);
    }
    if (tl_lookup_timer(maintimer) > FRAMETIME || buttons) {
        double mul1 = tl_lookup_timer(maintimer) / FRAMETIME;
        double su = 1 + (SPEEDUP - 1) * mul1;
        if (su > 2 * SPEEDUP)
            su = SPEEDUP;
        tl_reset_timer(maintimer);
        if (key & KEYUP)
            uih->speedup *= su, uih->maxstep *= su;
        else if (key & KEYDOWN)
            uih->speedup /= su, uih->maxstep /= su;
        if (key & (KEYUP | KEYDOWN)) {
            sprintf(str, TR("Message", "speed:%2.2f "),
                    (double)uih->speedup * (1.0 / STEP));
            uih_rmmessage(uih, spid);
            spid = uih_message(uih, str);
        }
    }
    lastkey = key;
    return;
}

struct image *MainWindow::makeImage(int width, int height)
{
    struct palette *palette;
    union paletteinfo info;
    info.truec.rmask = 0xff0000;
    info.truec.gmask = 0x00ff00;
    info.truec.bmask = 0x0000ff;
    palette =
        createpalette(0, 0, TRUECOLOR, 0, 0, NULL, NULL, NULL, NULL, &info);
    if (!palette) {
        x_error(TR("Error", "Can not create palette"));
        x_error(TR("Error", "XaoS is out of memory."));
        ui_quit(-1);
    }
    struct image *image =
        create_image_qt(width, height, palette, pixelwidth, pixelheight);
    if (!image) {
        x_error(TR("Error", "Can not create image"));
        x_error(TR("Error", "XaoS is out of memory."));
        ui_quit(-1);
    }
    widget->setImage(image);
    return image;
}

void MainWindow::resizeImage(int width, int height)
{
    /* Prevent crash on startup for Mac OS X */
    if (!uih)
        return;

    if (uih->incalculation) {
        uih_interrupt(uih);
        return;
    }
    uih_clearwindows(uih);
    uih_stoptimers(uih);
    uih_cycling_stop(uih);
    uih_savepalette(uih);
    assert(width > 0 && width < 65000 && height > 0 && height < 65000);
    if (width != uih->image->width || height != uih->image->height) {
        destroy_image(uih->image);
        destroypalette(uih->palette);
        struct image *image = makeImage(width, height);
        if (!uih_updateimage(uih, image)) {
            x_error(TR("Error", "Can not allocate tables"));
            x_error(TR("Error", "XaoS is out of memory."));
            ui_quit(-1);
        }
        tl_process_group(syncgroup, NULL);
        tl_reset_timer(maintimer);
        tl_reset_timer(arrowtimer);
        uih_newimage(uih);
    }
    uih_newimage(uih);
    uih_restorepalette(uih);
    uih->display = 1;
    uih_cycling_continue(uih);
}

/* Within a device pixel either way: the image is a whole number of pixels, and
 * most shapes cannot be met exactly at every size. */
bool MainWindow::imageHasAspect(int num, int den) const
{
    const QSize s = widget->imageSize();
    return qAbs((qint64)s.width() * den - (qint64)s.height() * num) <=
           qMax(num, den);
}

void MainWindow::setImageAspect(int num, int den)
{
    if (num <= 0 || den <= 0)
        return;
    /* The image keeps the pixels it has and takes the new shape, so they are
     * counted here, before anything moves. */
    const QSize now = widget->imageSize();
    const double pixels = (double)now.width() * now.height();
    /* Neither full screen nor a maximised window can take a size of its own,
     * so the window is brought back to its ordinary frame first, and measured
     * once it has settled there -- but with the pixels it had, not the ones
     * of the smaller frame it goes back to. */
    if (isFullScreen() || isMaximized()) {
        showNormal();
        QTimer::singleShot(0, this,
                           [=]() { resizeToAspect(num, den, pixels); });
        return;
    }
    resizeToAspect(num, den, pixels);
}

void MainWindow::resizeToAspect(int num, int den, double pixels)
{
    const qreal dpr = widget->devicePixelRatioF();
    /* What the window adds to the image: the menu bar inside, the title bar
     * and borders outside. Logical pixels, like the screen's measurements. */
    const QSize inside = size() - widget->size();
    const QSize outside = frameGeometry().size() - size();
    const QRect avail = screen()->availableGeometry();
    const int maxw = avail.width() - inside.width() - outside.width();
    const int maxh = avail.height() - inside.height() - outside.height();

    /* The same number of pixels in the new shape -- the window changes shape
     * rather than size -- unless that would not fit on the screen, when it is
     * the largest that does. The image is num*n by den*n device pixels. */
    double k = std::sqrt(pixels / ((double)num * den));
    k = qMin(k, qMin(maxw * dpr / num, maxh * dpr / den));
    int n = qMax(1, (int)k);

    /* The widget is sized in logical pixels and the image is round(logical *
     * dpr) device pixels, so on a scaled display some counts cannot be had at
     * all: at 125% one in every five. The nearest n below whose two sides can
     * both be had meets the shape to the pixel; if there were none, the
     * nearest the rounding allows would do. */
    auto logical = [dpr](int device) { return qMax(1, qRound(device / dpr)); };
    auto reachable = [&](int device) {
        return qRound(logical(device) * dpr) == device;
    };
    for (int m = n; m >= 1 && n - m < 64; m--)
        if (reachable(num * m) && reachable(den * m)) {
            n = m;
            break;
        }
    const QSize target(logical(num * n), logical(den * n));

    resize(target + inside);
    /* Kept on the screen: a window that grew is moved back from the right and
     * bottom edges, and never past the left and top ones. */
    QRect frame(frameGeometry().topLeft(), target + inside + outside);
    if (frame.right() > avail.right())
        frame.moveRight(avail.right());
    if (frame.bottom() > avail.bottom())
        frame.moveBottom(avail.bottom());
    if (frame.left() < avail.left())
        frame.moveLeft(avail.left());
    if (frame.top() < avail.top())
        frame.moveTop(avail.top());
    if (frame.topLeft() != frameGeometry().topLeft())
        move(frame.topLeft());

    /* The layout finishes after the resize, and whatever it gives the menu bar
     * comes off the image. Checked once it has settled, and made up. */
    QTimer::singleShot(0, this, [this, target]() {
        if (widget->size() != target && !isFullScreen() && !isMaximized())
            resize(size() + target - widget->size());
    });
}

xio_pathdata configfile;

void MainWindow::eventLoop()
{
    QTimer eventTimer;
    eventTimer.setTimerType(Qt::PreciseTimer);

    connect(&eventTimer, &QTimer::timeout, this, [=]() {
        int inmovement = 1;

        widget->setCursor(uih->play ? Qt::ForbiddenCursor : Qt::CrossCursor);

        if (uih->display) {
            uih_prepare_image(uih);
            uih_updatestatus(uih);
            widget->repaint();
            showStatus("");
        }

        int time = tl_process_group(syncgroup, nullptr);
        if (time != -1) {
            if (!inmovement && !uih->inanimation) {
                if (time > 1000000 / 50)
                    time = 1000000 / 50;
                if (time > delaytime) {
                    QThread::usleep(time - delaytime);
                    tl_update_time();
                }
            }
            inmovement = 1;
        }

        if (delaytime || maxframerate) {
            tl_update_time();
            time = tl_lookup_timer(loopt);
            tl_reset_timer(loopt);
            time = 1000000 / maxframerate - time;
            if (time < delaytime)
                time = delaytime;
            if (time) {
                QThread::usleep(time);
                tl_update_time();
            }
        }

        processQueue();
        processEvents(!inmovement && !uih->inanimation);
        inmovement = 0;

        /* the Julia set beside the picture, only while the engine is not at
         * work on the picture */
        if (uih->juliamode && juliaWindow != nullptr && !uih->incalculation &&
            !uih->display)
            juliaWindow->follow(widget->mousePosition().toPoint(),
                                widget->underMouse());

        if (shouldResize) {
            resizeImage(widget->imageSize().width(),
                        widget->imageSize().height());
            shouldResize = false;
        }
    });

    // Start the event timer
    eventTimer.start(0);

    // Enter the Qt event loop
    QCoreApplication::exec();
}

void MainWindow::showLayers(bool shown)
{
    if (shown && layerPanel == nullptr) {
        layerPanel = new LayerPanel(
            uih,
            [this](const menuitem *item, dialogparam *d) {
                menuActivate(item, d);
            },
            [this](const char *name) { showDialog(name); }, this);
        sharesKeys(layerPanel);
        QSettings settings;
        if (!layerPanel->restoreGeometry(
                settings.value("LayerPanel/geometry").toByteArray())) {
            /* the first time beside the picture where there is room, and
             * else over its right side */
            const QSize size = layerPanel->sizeHint();
            const QRect there = screen()->availableGeometry(),
                        window = frameGeometry();
            layerPanel->resize(size);
            layerPanel->move(
                qMax(there.left(), qMin(window.right() + 1,
                                        there.right() - size.width())),
                qMax(there.top(), window.top()));
        }
    }
    if (layerPanel != nullptr)
        layerPanel->setVisible(shown);
}

void MainWindow::showJulia(bool shown)
{
    if (shown && juliaWindow == nullptr) {
        juliaWindow =
            new JuliaWindow(uih, [this]() { uih_disablejulia(uih); }, this);
        sharesKeys(juliaWindow);
        QSettings settings;
        if (!juliaWindow->restoreGeometry(
                settings.value("JuliaWindow/geometry").toByteArray())) {
            /* beside the picture, below where the layers are */
            const QSize size = juliaWindow->sizeHint();
            const QRect there = screen()->availableGeometry(),
                        window = frameGeometry();
            juliaWindow->resize(size);
            juliaWindow->move(
                qMax(there.left(), qMin(window.right() + 1,
                                        there.right() - size.width())),
                qMax(there.top(), qMin(window.bottom() - size.height(),
                                       there.bottom() - size.height())));
        }
    }
    if (juliaWindow != nullptr)
        juliaWindow->setVisible(shown);
    /* not under the layers, which float as well */
    if (shown)
        juliaWindow->raise();
}

bool MainWindow::layersShown() const
{
    return layerPanel != nullptr && layerPanel->isVisible();
}

void MainWindow::updateMenus(const char *name)
{
    const struct menuitem *item;
    /* not an entry of a menu, but told the same way */
    if (name != NULL && !strcmp(name, "layers")) {
        if (layerPanel != nullptr)
            layerPanel->changed();
        return;
    }
    if (name != NULL && !strcmp(name, "fastjulia"))
        showJulia(uih->juliamode);
    if (name == NULL) {
        buildMenu(uih->menuroot);
        return;
    }
    item = menu_findcommand(name);
    if (item == NULL)
        return;
    if (item->flags & (MENUFLAG_CHECKBOX | MENUFLAG_RADIO)) {
        toggleMenu(name);
    }
}

void ui_updatemenus(struct uih_context *uih, const char *name)
{
    if (uih->data) {
        MainWindow *window = reinterpret_cast<MainWindow *>(uih->data);
        window->updateMenus(name);
    }
}

int MainWindow::showProgress(int display, const char *text, float percent)
{
    char str[80];
    processEvents(false);
    if (!uih->play) {
        if (uih->display) {
            if (nthreads == 1)
                uih_drawwindows(uih);
            widget->repaint();
            uih_cycling_continue(uih);
            display = 1;
        }
        if (!uih->interruptiblemode && !uih->play) {
            if (display) {
                if (percent)
                    sprintf(str, "%s %3.2f%%        ", text, (double)percent);
                else
                    sprintf(str, "%s          ", text);
                showStatus(str);
            }
        }
    }
    return 0;
}

static int ui_passfunc(struct uih_context *uih, int display, const char *text,
                       float percent)
{
    if (uih->data) {
        MainWindow *window = reinterpret_cast<MainWindow *>(uih->data);
        return window->showProgress(display, text, percent);
    }
    return 0;
}

void MainWindow::pleaseWait()
{
    char s[100];
    if (uih->play)
        return;
    widget->setCursor(Qt::WaitCursor);
    sprintf(s, TR("Message", "Please wait while calculating %s"),
            uih->fcontext->currentformula->name[!uih->fcontext->mandelbrot]);
    showStatus(s);
}

static void ui_message(struct uih_context *uih)
{
    if (uih->data) {
        MainWindow *window = reinterpret_cast<MainWindow *>(uih->data);
        window->pleaseWait();
    }
}

void MainWindow::chooseFont()
{
    QFontDialog *fontDialog = new QFontDialog(this);
    QSettings settings;
    QFont qfont(settings.value("MainWindow/messageFontFamily").toString(),
        settings.value("MainWindow/messageFontSize").toInt());
    fontDialog->setCurrentFont(qfont);
    connect(fontDialog, &QFontDialog::fontSelected,
            [=](const QFont &messageFont) {
                QSettings settings;
                settings.setValue("MainWindow/messageFontFamily", messageFont.family());
                settings.setValue("MainWindow/messageFontSize",
                                  messageFont.pointSize());
                uih->font = (void *) &messageFont;
            });
    fontDialog->open();
}

MainWindow::MainWindow(QWidget *parent) : QMainWindow(parent)
{
    menuBarRef = menuBar();
    /* XaoS_NAME rather than the application name: the quad build shows which
     * one it is, while the name given to Qt stays the same for both so that
     * they go on sharing their settings. */
    setWindowTitle(XaoS_NAME);
    setMouseTracking(true);

    widget = new FractalWidget();
    setCentralWidget(widget);

    readSettings();

    widget->setCursor(Qt::WaitCursor);
    showStatus("Initializing. Please wait.");
    show();

    QScreen *screen = windowHandle()->screen();
    if (!pixelwidth)
        pixelwidth = 2.54 / screen->physicalDotsPerInchX();
    if (!pixelheight)
        pixelheight = 2.54 / screen->physicalDotsPerInchY();

    int width = widget->imageSize().width();
    int height = widget->imageSize().height();
    struct image *image = makeImage(width, height);
    uih = uih_mkcontext(PIXELSIZE, image, ui_passfunc, ui_message,
                        ui_updatemenus);
    uih->data = this;
    widget->setContext(uih);
    uih->font = &messageFont;
    buildMenu(uih->menuroot);
    uih->fcontext->version++;
    uih_newimage(uih);
    QSettings settings;

    // Try to load a catalog for the current language and if it doesn't exist,
    // default to English. Fixes "No catalog loaded" messages on tutorials
    // when using a language XaoS doesn't support
    //if (!uih_loadcatalog(uih, QLocale::system().name().left(2).toUtf8()))
    if (!uih_loadcatalog(uih, QString(getLanguage()).left(2).toUtf8()))
        uih_loadcatalog(uih, "en");

    tl_update_time();
    maintimer = tl_create_timer();
    arrowtimer = tl_create_timer();
    loopt = tl_create_timer();
    tl_reset_timer(maintimer);
    tl_reset_timer(arrowtimer);

    if (getenv("HOME") != NULL) {
        char home[256], *env = getenv("HOME");
        int maxsize =
            255 - (int)strlen(CONFIGFILE) - 1; /*Avoid buffer overflow */
        int i;
        for (i = 0; i < maxsize && env[i]; i++)
            home[i] = env[i];
        home[i] = 0;
        xio_addfname(configfile, home, CONFIGFILE);
    } else
        xio_addfname(configfile, XIO_EMPTYPATH, CONFIGFILE);
    xio_file f = xio_ropen(configfile); /*load the configuration file */
    if (f != XIO_FAILED) {
        uih_load(uih, f, configfile);
        if (uih->errstring) {
            x_error("Configuration file %s load failed", configfile);
            uih_printmessages(uih);
            x_error("Hint: try to remove it");
            ui_quit(1);
        }
    }

    const menuitem *item;
    dialogparam *d;
    while ((item = menu_delqueue(&d)) != NULL)
        menu_activate(item, uih, d);
    uih_resetundo(uih);

    char welcome[80];
    sprintf(welcome, TR("Message", "Welcome to %s version %s"), XaoS_NAME,
            XaoS_VERSION);
    uih_message(uih, welcome);
    if (settings.value("LayerPanel/visible", false).toBool())
        showLayers(true);
    if (printspeed)
        printSpeed();

#ifdef __EMSCRIPTEN__
    // Obtain a command via URL:
    emscripten::val location = emscripten::val::global("location");
    auto href = location["href"].as<std::string>();
    int q = href.find("?");
    if (q == std::string::npos) {
        return; // No command was started with "?", stop and return.
    }
    auto command = href.substr(q + 1);
    if (command.length() == 0) {
        return; // No command was given, stop and return.
    }
    // std::cerr << "command = " << command << "\n";

    // Manual url_decode:
    const char *src = command.c_str();
    char *dst = new char[command.length() + 1];
    char *com = dst;
    // Taken from https://stackoverflow.com/questions/2673207/c-c-url-decode-library
    char a, b;
    while (*src) {
        if ((*src == '%') &&
            ((a = src[1]) && (b = src[2])) &&
            (isxdigit(a) && isxdigit(b))) {
            if (a >= 'a')
                a -= 'a'-'A';
            if (a >= 'A')
                a -= ('A' - 10);
            else
                a -= '0';
            if (b >= 'a')
                b -= 'a'-'A';
            if (b >= 'A')
                b -= ('A' - 10);
            else
                b -= '0';
            *dst++ = 16*a+b;
            src+=3;
        } else if (*src == '+') {
            *dst++ = ' ';
            src++;
        } else {
            *dst++ = *src++;
        }
    }
    *dst++ = '\0';
    // printf("command = %s\n", com);
    uih_loadstr(uih, com);
    uih_resetundo(uih);
#endif

}

MainWindow::~MainWindow()
{
    /* The image is the window's -- makeImage made it -- but the context is
     * where it is kept, and uih_freecontext frees the context itself. So it
     * is taken out first. It used to be read back afterwards, from the freed
     * context: mostly still there, and so mostly no harm, until something
     * had moved the heap on -- the palette editor, say -- and XaoS crashed on
     * closing, reading the image or calling through its free pointer. The
     * 0xFEEEFEEEFEEEFEEE once guarded against here was the same read, caught
     * where the heap had filled the freed block. */
    struct image *image = uih->image;
    uih_cycling_off(uih);
    uih_freecatalog(uih);
    uih_freecontext(uih);
    uih = NULL;
    tl_free_timer(maintimer);
    tl_free_timer(arrowtimer);
    tl_free_timer(loopt);
    destroypalette(image->palette);
    destroy_image(image);
}

void MainWindow::readSettings()
{
    QSettings settings;
    restoreGeometry(settings.value("MainWindow/geometry").toByteArray());
    restoreState(settings.value("MainWindow/windowState").toByteArray());
    QString fontFamily = settings
                             .value("MainWindow/messageFontFamily",
                                    QApplication::font().family())
                             .toString();
    int fontSize = settings
                       .value("MainWindow/messageFontSize",
                              12)
                       .toInt();
    messageFont = QFont(fontFamily, fontSize);

}

void MainWindow::writeSettings()
{
    QSettings settings;
    settings.setValue("MainWindow/geometry", saveGeometry());
    settings.setValue("MainWindow/windowState", saveState());
    settings.setValue("LayerPanel/visible", layersShown());
    if (layerPanel != nullptr)
        settings.setValue("LayerPanel/geometry", layerPanel->saveGeometry());
    if (juliaWindow != nullptr)
        settings.setValue("JuliaWindow/geometry", juliaWindow->saveGeometry());
}

void MainWindow::closeEvent(QCloseEvent *)
{
    writeSettings();
    ui_quit(0);
}

QKeySequence::StandardKey MainWindow::keyForItem(const QString &name)
{
    if (name == "initstate")
        return QKeySequence::New;
    if (name == "loadpos")
        return QKeySequence::Open;
    if (name == "savepos")
        return QKeySequence::Save;
    if (name == "quit")
        return QKeySequence::Quit;
    if (name == "undo")
        return QKeySequence::Undo;
    if (name == "redo")
        return QKeySequence::Redo;
    if (name == "fullscreen" || name == "fullscreena")
        return QKeySequence::FullScreen;
    if (name == "interrupt")
        return QKeySequence::Cancel;
    if (name == "recalculate")
        return QKeySequence::Refresh;
    if (name == "help")
        return QKeySequence::HelpContents;
    if (name == "copyurl")
        return QKeySequence::Copy;
    if (name == "saveimg")
        return QKeySequence::SaveAs;
    if (name == "fractalinfo")
        return QKeySequence::WhatsThis;
    /* ZoomIn and ZoomOut are Ctrl++ and Ctrl+- on this platform -- asked of
     * QKeySequence::keyBindings rather than assumed -- so they belong to the
     * commands that zoom. They used to be spent on the autopilot, which does
     * not zoom in in any sense, and that left two actions claiming Ctrl++:
     * Qt calls it an ambiguous overload and then honours neither. */
    if (name == "zoomin2")
        return QKeySequence::ZoomIn;
    if (name == "zoomout2")
        return QKeySequence::ZoomOut;

    return QKeySequence::UnknownKey;
}

void MainWindow::buildMenu(const char *name)
{
    /* clear() takes the menus off the bar but leaves them owned by it, and a
     * QAction keeps its shortcut registered on the window for as long as it
     * exists. Rebuilding without destroying them therefore leaves a second
     * action claiming every sequence, and a third, and so on -- which Qt
     * reports as an ambiguous shortcut overload and then honours for none of
     * them. The menus are rebuilt whenever a checkable item changes, so this
     * accumulated steadily; it only became visible once a menu item carried a
     * shortcut that anyone pressed.
     *
     * deleteLater rather than delete: a rebuild can be triggered from inside a
     * menu action, and destroying the menu that is emitting would take the
     * ground out from under it. */
    for (QAction *action : menuBarRef->actions())
        if (QMenu *menu = action->menu()) {
            /* Unparented before it is scheduled for deletion, not merely
             * scheduled: deleteLater defers the destruction to the next turn
             * of the event loop, and until then the old menu is still a child
             * of the bar. toggleMenu finds the action to tick by name with
             * findChild, which searches children -- so it could find a stale
             * one and set its state while the visible item kept the old tick.
             * Checkboxes changed from code, rather than by being clicked,
             * were the ones that showed it. */
            menu->setParent(nullptr);
            menu->deleteLater();
        }
    menuBarRef->clear();
    foreach (QAction *action, actions())
        removeAction(action);

    const menuitem *item;
    for (int i = 0; (item = menu_item(name, i)) != NULL; i++) {
        if (item->type == MENU_SUBMENU) {
            QMenu *menu = menuBarRef->addMenu(QString(item->name));
            buildMenu(item->shortname, menu, false);
        }
    }
}

void MainWindow::buildMenu(const char *name, QMenu *parent, bool numbered)
{
    QActionGroup *group = 0;

    connect(parent, SIGNAL(aboutToShow()), SLOT(updateMenuCheckmarks()));

    const menuitem *item;
    for (int i = 0, n = 0; (item = menu_item(name, i)) != NULL; i++) {

        QString itemName(item->name);
        if (numbered) {
            char c;
            if (n < 9)
                c = n + '1';
            else if (n == 9)
                c = '0';
            else
                c = 'A' + n - 10;
            itemName = QString::asprintf("&%c ", c) + itemName;

            if (item->type != MENU_SEPARATOR)
                n++;
        }

        if (item->type == MENU_DIALOG || item->type == MENU_CUSTOMDIALOG)
            itemName += "...";

        if (item->type == MENU_SEPARATOR) {
            parent->addSeparator();
        } else if (item->type == MENU_SUBMENU) {
            QMenu *menu = parent->addMenu(itemName);
            buildMenu(item->shortname, menu, numbered);
        } else {
            QAction *action = new QAction(itemName, parent);
            /* The two-times steps take Qt's own ZoomIn and ZoomOut, through
             * keyForItem above. Only the ten-times pair needs a sequence of
             * its own, and it takes the same keys with Alt added -- so the
             * four read as two pairs. Alt and not Shift: plus is itself a
             * shifted key on most layouts, so Ctrl+Shift++ would arrive as
             * the same event as Ctrl++. */
            const QString custom =
                item->shortname == QString("zoomin10") ? "Ctrl+Alt++"
                : item->shortname == QString("zoomout10")
                    ? "Ctrl+Alt+-"
                    : QString();
            if (!custom.isEmpty())
                action->setShortcut(QKeySequence(custom));
            else
                action->setShortcuts(keyForItem(item->shortname));
            action->setObjectName(item->shortname);
            if (item->flags & (MENUFLAG_RADIO | MENUFLAG_CHECKBOX)) {
                action->setCheckable(true);
                action->setChecked(menu_enabled(item, uih));
                if (item->flags & MENUFLAG_RADIO) {
                    if (!group)
                        group = new QActionGroup(parent);
                    action->setActionGroup(group);
                }
            }
            connect(action, SIGNAL(triggered()), this,
                    SLOT(activateMenuItem()));
            parent->addAction(action);
            if (action->shortcut() != QKeySequence::UnknownKey)
                addAction(
                    action); // so that shortcuts work when menubar is hidden
        }
    }
}

void MainWindow::popupMenu(const char *name)
{
    QMenu *menu = new QMenu(this);
    buildMenu(name, menu, true);
    menu->exec(QCursor::pos());
    delete menu;
}

void MainWindow::toggleMenu(const char *name)
{
    const menuitem *item = menu_findcommand(name);
    QAction *action = menuBarRef->findChild<QAction *>(name);
    if (action)
        action->setChecked(menu_enabled(item, uih));
}

void MainWindow::activateMenuItem()
{
    QAction *action = qobject_cast<QAction *>(sender());
    const menuitem *item = menu_findcommand(action->objectName().toUtf8());
    menuActivate(item, NULL);
}

void MainWindow::updateMenuCheckmarks()
{
    QMenu *menu = qobject_cast<QMenu *>(sender());
    foreach (QAction *action, menu->actions()) {
        if (action->isCheckable()) {
            const menuitem *item =
                menu_findcommand(action->objectName().toUtf8());
            action->setChecked(menu_enabled(item, uih));
        }
    }
}

struct palette *gradientpal; QSpinBox *seedno, *algono, *shiftno; QLabel *img;

void MainWindow::updateVisualiser()
{
    // Get updated Colors
    int colors[101][3];
    getPaletteColor(gradientpal, seedno->value(),
                    algono->value()-1 < 0? 0:algono->value()-1, shiftno->value(), colors);

    // Load Curve
    QImage palImage(100, 1, QImage::Format_RGB32);

    // Fill Curve
    for(int i=0;i<100;i++) {
        QRgb value = qRgb(colors[i][0], colors[i][1], colors[i][2]);
        palImage.setPixelColor(i, 0, value);
    }

    // Save Result
    QPixmap newImage = QPixmap::fromImage(palImage.scaled(algono->width(),
                                                          algono->height()));
    img->setPixmap(newImage);
}

unsigned char newColors[32][3];

void MainWindow::colorPicker()
{
    QPushButton* button = qobject_cast<QPushButton*>(sender());
    int idx = button->objectName().toInt();
    QColorDialog* qColorDialog = new QColorDialog(this);
    QColor currentColor(newColors[idx][0], newColors[idx][1], newColors[idx][2]);
    qColorDialog->setCurrentColor(currentColor);
    qColorDialog->setModal(false);
    connect(qColorDialog, &QColorDialog::colorSelected, qColorDialog,
            [=](const QColor &color) {
                QPalette pal = button->palette();
                button->setAutoFillBackground(true);
                pal.setColor(QPalette::Button, color);
                button->setPalette(pal);
                button->update();
                newColors[idx][0] = color.red();
                newColors[idx][1] = color.green();
                newColors[idx][2] = color.blue();
            });
    qColorDialog->open();
}

void MainWindow::showDialog(const char *name)
{
    const menuitem *item = menu_findcommand(name);
    if (!item)
        return;

    const menudialog *dialog = menu_getdialog(uih, item);
    if (!dialog)
        return;

    int nitems;
    for (nitems = 0; dialog[nitems].question; nitems++)
        ;

    int dtype = dialog->type;
    if (nitems > 1) {
        dtype = DIALOG_CUSTOM;
    }

    if (nitems == 1 &&
        (dialog[0].type == DIALOG_IFILE || dialog[0].type == DIALOG_OFILE)) {
        QString filter =
            QString("*.%1").arg(QFileInfo(dialog[0].defstr).completeSuffix());
        QSettings settings;
        QString fileLocation =
            settings.value("MainWindow/lastFileLocation", QDir::homePath())
                .toString();
        if (dialog[0].type == DIALOG_IFILE) {
            // fileName = QFileDialog::getOpenFileName(this, item->name, fileLocation, filter);
            QFileDialog *qFileDialog = new QFileDialog(this);
            // qFileDialog->setWindowTitle(dialog->question);
            qFileDialog->setWindowTitle(item->name);
            qFileDialog->setDirectory(fileLocation);
            qFileDialog->setNameFilter(filter);
            connect(qFileDialog, &QFileDialog::fileSelected,
                    [=](const QString &value) {
                        QString fileName = value;
                        if (!fileName.isNull()) {
                            QString ext = "." + QFileInfo(dialog[0].defstr).suffix();

                            if (!fileName.endsWith(".xpf") and !fileName.endsWith(".png")
                                and !fileName.endsWith(ext))
                                fileName += ext;

                            dialogparam *param = (dialogparam *)malloc(sizeof(dialogparam));
                            param->dstring = strdup(fileName.toUtf8());
                            menuActivate(item, param);
                            QSettings settings;
                            settings.setValue("MainWindow/lastFileLocation",
                                QFileInfo(fileName).absolutePath());
                        }
            });
            qFileDialog->open();
        }
        else if (dialog[0].type == DIALOG_OFILE) {
            char defname[256];
            strcpy(defname,
                   QDir(fileLocation).filePath(dialog[0].defstr).toUtf8());
            char *split = strchr(defname, '*');
            *split = 0;
            strcpy(defname, xio_getfilename(defname, split + 1));
            // fileName = QFileDialog::getSaveFileName(this, item->name, defname, filter);
            QFileDialog *qFileDialog = new QFileDialog(this);
            qFileDialog->setWindowTitle(item->name);
            qFileDialog->setDirectory(fileLocation);
            qFileDialog->setNameFilter(filter);
            qFileDialog->setAcceptMode(QFileDialog::AcceptSave);
            connect(qFileDialog, &QFileDialog::fileSelected,
                    [=](const QString &value) {
                        QString fileName = value;
                        if (!fileName.isNull()) {
                            QString ext = "." + QFileInfo(dialog[0].defstr).suffix();

                            if (!fileName.endsWith(".xpf") and !fileName.endsWith(".png")
                                and !fileName.endsWith(ext))
                                fileName += ext;

                        dialogparam *param = (dialogparam *)malloc(sizeof(dialogparam));
                        param->dstring = strdup(fileName.toUtf8());
                        menuActivate(item, param);
                        QSettings settings;
                        settings.setValue("MainWindow/lastFileLocation",
                              QFileInfo(fileName).absolutePath());
                        }
            });
            qFileDialog->open();
        }
    } else {

        dialogparam *param = (dialogparam *)malloc(sizeof(dialogparam));
        switch (dtype) {
            case DIALOG_INT:
            case DIALOG_FLOAT:
            case DIALOG_STRING:
            case DIALOG_KEYSTRING:
            {
                QInputDialog *qInputDialog = new QInputDialog(this);
                qInputDialog->setLabelText(dialog->question);
                qInputDialog->setWindowTitle(item->name);
                switch (dialog->type) {
                    case DIALOG_INT:
                    {
                        qInputDialog->setIntMaximum(1000000000);
                        qInputDialog->setIntMinimum(-1000000000);
                        qInputDialog->setIntValue(dialog->defint);
                        connect(qInputDialog, &QInputDialog::intValueSelected, qInputDialog,
                            [=](const long int &value) {
                                param->dint = value;
                                menuActivate(item, param);
                            });
                        break;
                    }
                    case DIALOG_FLOAT:
                    {
                        /* Typed rather than spun.
                         *
                         * The spin box this used keeps two decimal places
                         * unless told otherwise, so 0.01 survived and 0.001
                         * became nothing: a Newton convergence of a millionth
                         * could not be entered at all. Giving it more decimals
                         * would only move the wall, these values spanning many
                         * orders of magnitude, and it would still refuse
                         * exponent notation.
                         *
                         * A line of text takes 1e-9 as readily as 0.5, and is
                         * what the several-field dialog beside this one has
                         * always used -- read back with the same reader, so a
                         * quad build keeps the digits a double would drop. */
                        qInputDialog->setInputMode(QInputDialog::TextInput);
                        qInputDialog->setTextValue(
                            CustomDialog::format(dialog->deffloat));
                        connect(qInputDialog, &QInputDialog::textValueSelected, qInputDialog,
                            [=](const QString &text) {
                                char *end;
                                QByteArray typed = text.toUtf8();
                                param->number = xstrtonum(typed.constData(), &end);
                                menuActivate(item, param);
                            });
                        break;
                    }
                    case DIALOG_STRING:
                    {
                        qInputDialog->setTextValue(dialog->defstr);
                        connect(qInputDialog, &QInputDialog::textValueSelected, qInputDialog,
                            [=](const QString &text) {
                                    param->dstring = strdup((char *) text.toStdString().c_str());
                                menuActivate(item, param);
                            });
                        break;
                    }
                    case DIALOG_KEYSTRING:
                    {
                        qInputDialog->setTextValue(dialog->defstr);
                        connect(qInputDialog, &QInputDialog::textValueSelected, qInputDialog,
                            [=](const QString &text) {
                                    param->dstring = strdup((char *) text.toStdString().c_str());
                                menuActivate(item, param);
                            });
                        break;
                    }
                }
                qInputDialog->open();
                break;
            }
            case DIALOG_COORD:
            {
                QDialog *qDialog = new QDialog(this);
                qDialog->setWindowTitle(item->name);
                QBoxLayout *dialogLayout = new QBoxLayout(QBoxLayout::TopToBottom, qDialog);
                QFormLayout *formLayout = new QFormLayout();
                QString label(dialog->question);
                QLineEdit *real = new QLineEdit(CustomDialog::format(dialog->deffloat), qDialog);
                QFontMetrics metric(real->font());
                real->setMinimumWidth(metric.horizontalAdvance(real->text()) * 1.1);
                real->setObjectName("real");
                QLineEdit *imag = new QLineEdit(CustomDialog::format(dialog->deffloat2), qDialog);
                imag->setObjectName("imag");
                imag->setMinimumWidth(metric.horizontalAdvance(imag->text()) * 1.1);
                // imag->setValidator(new QDoubleValidator(imag));
                QBoxLayout *layout = new QBoxLayout(QBoxLayout::LeftToRight);
                layout->setContentsMargins(0, 0, 0, 0);
                layout->addWidget(real);
                layout->addWidget(new QLabel("+", qDialog));
                layout->addWidget(imag);
                layout->addWidget(new QLabel("i", qDialog));
                formLayout->addRow(label, layout);
                dialogLayout->addLayout(formLayout);
                QDialogButtonBox *buttonBox =
                    new QDialogButtonBox((QDialogButtonBox::Ok | QDialogButtonBox::Cancel),
                                         Qt::Horizontal, qDialog);
                connect(buttonBox, SIGNAL(accepted()), qDialog, SLOT(accept()));
                connect(buttonBox, SIGNAL(rejected()), qDialog, SLOT(reject()));
                connect(real, SIGNAL(textEdited(QString)), qDialog, SLOT(update()));
                dialogLayout->addWidget(buttonBox);
                qDialog->setLayout(dialogLayout);
                connect(qDialog, &QDialog::accepted, qDialog,
                        [=](void){
                            /* Read at the build's precision, as the coordinate
                             * dialog in customdialog.cpp does. QString::toDouble
                             * would have cut the value down to a double however
                             * many digits the user typed, which matters as soon
                             * as number_t is wider than one. */
                            char *ps;
                            QLineEdit *real = qDialog->findChild<QLineEdit *>("real");
                            param->dcoord[0] = xstrtonum(real->text().toUtf8(), &ps);
                            QLineEdit *imag = qDialog->findChild<QLineEdit *>("imag");
                            param->dcoord[1] = xstrtonum(imag->text().toUtf8(), &ps);
                            menuActivate(item, param);
                        });
                qDialog->adjustSize(); // this is sometimes too high in WASM, FIXME, maybe Qt6 bug?
                qDialog->open();
                break;
            }
            case DIALOG_PALSLIDER:
            {
                QDialog *qDialog = new QDialog(this);
                qDialog->setWindowTitle(item->name);
                QBoxLayout *dialogLayout = new QBoxLayout(QBoxLayout::TopToBottom, qDialog);
                gradientpal = clonepalette(uih->image->palette);
                uih_context *palcontext;
                palcontext = uih;
                // 3 inputs decide color, Algorithm Number, Seed and shift
                // For Algorithm number
                QSlider *seedslider, *algoslider, *shiftslider;
                algono = new QSpinBox(this);
                QString label(dialog->question);
                algono->setObjectName(label + "algono");
                algono->setValue(palcontext->palettetype);
                /* However many there are, not the three there used to be: the
                 * box was written with the number in it and the slider beside
                 * it with the constant, so the two disagreed the moment a
                 * fourth was added and the box would not count past three. */
                algono->setRange(1, PALGORITHMS);
                /* and its name after it, as the box's own suffix: the preview
                 * takes its width from the box, so a label beside it would
                 * narrow the preview */
                algono->setSuffix(QString("   ") +
                                  TR("Palette", palette_algorithm_name(algono->value())));
                connect(algono, &QSpinBox::valueChanged, algono, [](int n) {
                    algono->setSuffix(QString("   ") +
                                      TR("Palette", palette_algorithm_name(n)));
                });

                // Algo Slider
                algoslider = new QSlider(Qt::Horizontal, qDialog);
                algoslider->setObjectName(label + "-algono");
                algoslider->setRange(1, PALGORITHMS);
                algoslider->setValue(algono->value());
                // algoslider->setMinimumWidth(this->width()*2);

                // For Seed Number
                seedno = new QSpinBox(qDialog);
                seedno->setObjectName(label + "seedno");
                seedno->setRange(0, gradientpal->size);
                seedno->setValue(palcontext->paletteseed);

                // Seed Slider
                seedslider = new QSlider(Qt::Horizontal, qDialog);
                seedslider->setObjectName(label + "-seedno");
                seedslider->setRange(0, gradientpal->size);
                seedslider->setValue(seedno->value());

                // For Shift Number
                shiftno = new QSpinBox(this);
                shiftno->setObjectName(label + "shiftno");
                shiftno->setRange(0, gradientpal->size);
                shiftno->setValue(palcontext->paletteshift + palcontext->manualpaletteshift);

                // Shift Slider
                shiftslider = new QSlider(Qt::Horizontal, qDialog);
                shiftslider->setObjectName(label + "-shiftno");
                shiftslider->setRange(0, gradientpal->size);
                shiftslider->setValue(shiftno->value());

                // Add them to Layout
                QFormLayout *formLayout = new QFormLayout();
                formLayout->addRow(TR("Dialog", "Algorithm"), algono);
                formLayout->addWidget(algoslider);
                formLayout->addRow(TR("Dialog", "Seed"), seedno);
                formLayout->addWidget(seedslider);
                formLayout->addRow(TR("Dialog", "Shift"), shiftno);
                formLayout->addWidget(shiftslider);

                img = new QLabel(qDialog);
                img->setScaledContents(true);
                formLayout->addRow(img);
                updateVisualiser();

                connect(algono,SIGNAL(valueChanged(int)), algoslider, SLOT(setValue(int)));
                connect(algoslider, SIGNAL(valueChanged(int)), algono, SLOT(setValue(int)));
                connect(algono, SIGNAL(valueChanged(int)), this, SLOT(updateVisualiser()));
                connect(seedno,SIGNAL(valueChanged(int)), seedslider, SLOT(setValue(int)));
                connect(seedslider, SIGNAL(valueChanged(int)), seedno, SLOT(setValue(int)));
                connect(seedno, SIGNAL(valueChanged(int)), this, SLOT(updateVisualiser()));
                connect(shiftno,SIGNAL(valueChanged(int)), shiftslider, SLOT(setValue(int)));
                connect(shiftslider, SIGNAL(valueChanged(int)), shiftno, SLOT(setValue(int)));
                connect(shiftno, SIGNAL(valueChanged(int)), this, SLOT(updateVisualiser()));

                dialogLayout->addLayout(formLayout);
                QDialogButtonBox *buttonBox =
                    new QDialogButtonBox((QDialogButtonBox::Ok | QDialogButtonBox::Cancel),
                                         Qt::Horizontal, qDialog);

                connect(buttonBox, SIGNAL(accepted()), qDialog, SLOT(accept()));
                connect(buttonBox, SIGNAL(rejected()), qDialog, SLOT(reject()));

                dialogLayout->addWidget(buttonBox);
                qDialog->setLayout(dialogLayout);

                connect(qDialog, &QDialog::accepted, qDialog,
                        [=](void){
                            QSlider *algo = qDialog->findChild<QSlider *>(label + "-algono");
                            palcontext->palettetype = algo->sliderPosition();
                            palcontext->manualpaletteshift = 0;
                            QSlider *seed = qDialog->findChild<QSlider *>(label + "-seedno");
                            palcontext->paletteseed = seed->sliderPosition();
                            QSlider *shift = qDialog->findChild<QSlider *>(label + "-shiftno");
                            palcontext->paletteshift = shift->sliderPosition();
                            param->dint = 1;
                            menuActivate(item, param);
                            destroypalette(gradientpal);
                        });
                qDialog->open();
                break;
            }
            case DIALOG_PALPICKER:
            {
                QDialog *qDialog = new QDialog(this);
                qDialog->setWindowTitle(item->name);
                QBoxLayout *dialogLayout = new QBoxLayout(QBoxLayout::TopToBottom, qDialog);

                uih_context *palcontext;
                palcontext = uih;
                getDEFSEGMENTColor(newColors);

                QList< QPushButton* > buttons;
                QBoxLayout *layout1 = new QBoxLayout(QBoxLayout::LeftToRight);
                QBoxLayout *layout2 = new QBoxLayout(QBoxLayout::LeftToRight);
                QBoxLayout *layout3 = new QBoxLayout(QBoxLayout::LeftToRight);
                for(auto bidx = 0; bidx < 31; ++bidx ) {
                        auto button = new QPushButton{ QString::number(bidx) };
                        button->setObjectName(QString::number(bidx));
                        QColor color(newColors[bidx][0], newColors[bidx][1], newColors[bidx][2]);
                        QPalette pal = button->palette();
                        button->setAutoFillBackground(true);
                        pal.setColor(QPalette::Button, color);
                        button->setPalette(pal);
                        button->update();
                        buttons << button;
                        if(bidx <= 10)
                    layout1->addWidget(button);
                        else if(bidx>10 and bidx <= 20)
                    layout2->addWidget(button);
                        else
                    layout3->addWidget(button);

                    connect(button, SIGNAL(clicked()), this, SLOT(colorPicker()));
                }
                QFormLayout *formLayout = new QFormLayout();
                formLayout->addRow(layout1);
                formLayout->addRow(layout2);
                formLayout->addRow(layout3);
                dialogLayout->addLayout(formLayout);
                QDialogButtonBox *buttonBox =
                    new QDialogButtonBox((QDialogButtonBox::Ok | QDialogButtonBox::Cancel),
                                         Qt::Horizontal, qDialog);

                connect(buttonBox, SIGNAL(accepted()), qDialog, SLOT(accept()));
                connect(buttonBox, SIGNAL(rejected()), qDialog, SLOT(reject()));

                dialogLayout->addWidget(buttonBox);
                qDialog->setLayout(dialogLayout);

                connect(qDialog, &QDialog::accepted, qDialog,
                        [=](void){
                            mkcustompalette(palcontext->image->palette, newColors);
                            menuActivate(item, param);
                        });
                qDialog->open();
                break;
            }
            case DIALOG_LIST: // This is used only in Formulas/UserFormulas
            {
                QDialog *qDialog = new QDialog(this);
                qDialog->setWindowTitle(item->name);
                QBoxLayout *dialogLayout = new QBoxLayout(QBoxLayout::TopToBottom, qDialog);
                QString label(dialog->question);

                /* The bar: as many lines as the formula takes, going on to
                 * the next between names. It used to be an editable combo
                 * box, one line wide however long the formula. */
                FormulaEdit *edit = new FormulaEdit(qDialog);
                edit->setObjectName(label + "-data");
                /* Once a formula has been chosen here since the program
                 * started, the formula in use, written out, to be changed or
                 * kept. Before that, empty, with the formula used last faint
                 * in it -- or the formula in use the very first time, when
                 * there is nothing faint to show. The ones used before are a
                 * step up away either way. */
                static bool chosen = false;
                const QStringList used = formula_history();
                if (chosen || used.isEmpty())
                    edit->setPlainText(QString::fromUtf8(dialog->defstr));
                edit->moveCursor(QTextCursor::End);

                /* Beside the bar, a step back through the formulas used
                 * before and one forward again, each greyed where there is
                 * nowhere further to go. They take no focus, so that Tab
                 * goes from the bar to the buttons below as it did. */
                QToolButton *older = new QToolButton(qDialog);
                older->setObjectName(label + "-older");
                older->setArrowType(Qt::UpArrow);
                older->setFocusPolicy(Qt::NoFocus);
                older->setToolTip(TR("Dialog", "Older formula (Up)"));
                older->setAccessibleName(TR("Dialog", "Older formula (Up)"));
                QToolButton *newer = new QToolButton(qDialog);
                newer->setObjectName(label + "-newer");
                newer->setArrowType(Qt::DownArrow);
                newer->setFocusPolicy(Qt::NoFocus);
                newer->setToolTip(TR("Dialog", "Newer formula (Down)"));
                newer->setAccessibleName(TR("Dialog", "Newer formula (Down)"));
                edit->setOnStep([edit, older, newer]() {
                    older->setEnabled(edit->canStepOlder());
                    newer->setEnabled(edit->canStepNewer());
                });
                edit->setHistory(used);
                connect(older, &QToolButton::clicked, edit,
                        [edit]() { edit->stepOlder(); });
                connect(newer, &QToolButton::clicked, edit,
                        [edit]() { edit->stepNewer(); });
                /* The two arrows together as tall as the bar with one line
                 * in it, and the label as tall as that line and centred on
                 * it: all three line up on the first line, however many the
                 * formula takes. Left to themselves the arrows were taller
                 * than a one-line bar, which sat lower than the label. */
                const int line = edit->lineHeight();
                older->setFixedSize(line, line / 2);
                newer->setFixedSize(line, line - line / 2);
                QVBoxLayout *steps = new QVBoxLayout();
                steps->setSpacing(0);
                steps->addWidget(older);
                steps->addWidget(newer);
                steps->addStretch();
                QHBoxLayout *field = new QHBoxLayout();
                field->addWidget(edit, 0, Qt::AlignTop);
                field->addLayout(steps);

                QLabel *name = new QLabel(label, qDialog);
                name->setBuddy(edit);
                name->setFixedHeight(line);
                name->setAlignment(Qt::AlignLeft | Qt::AlignVCenter);
                QFormLayout *formLayout = new QFormLayout();
                formLayout->addRow(name, field);

                /* The line under the bar. It is there whether or not there is
                 * anything to say, and two lines high so that a long signature
                 * wraps rather than widening the dialog: a dialog that changed
                 * size under the cursor would be worse than no hint at all. */
                QLabel *hint = new QLabel(qDialog);
                hint->setObjectName(label + "-hint");
                hint->setTextFormat(Qt::RichText);
                hint->setWordWrap(true);
                hint->setAlignment(Qt::AlignLeft | Qt::AlignTop);
                hint->setMinimumHeight(
                    2 * QFontMetrics(hint->font()).lineSpacing());
                formLayout->addRow(QString(), hint);
                dialogLayout->addLayout(formLayout);

                {
                    auto showHint = [hint, edit]() {
                        hint->setText(formula_hint_text(
                            edit->toPlainText(), edit->textCursor().position()));
                    };
                    /* Both, and neither implies the other: typing moves the
                     * cursor without the text having to change under it, and
                     * an arrow key changes where one is without typing. */
                    connect(edit, &QTextEdit::textChanged, hint, showHint);
                    connect(edit, &QTextEdit::cursorPositionChanged, hint,
                            showHint);
                    showHint();
                }

                QDialogButtonBox *buttonBox =
                    new QDialogButtonBox((QDialogButtonBox::Ok | QDialogButtonBox::Cancel),
                                         Qt::Horizontal, qDialog);

                /* The formulas used before, which the combo box held in its
                 * list, in a window of their own: a long formula is more than
                 * a list line can show, and the window says how long. */
                QPushButton *history = buttonBox->addButton(
                    TR("Dialog", "History..."), QDialogButtonBox::ActionRole);
                history->setAutoDefault(false);
                history->setEnabled(!used.isEmpty());
                connect(history, &QPushButton::clicked, qDialog,
                        [qDialog, edit]() {
                            formula_history_open(
                                qDialog, [edit](const QString &formula) {
                                    edit->setPlainText(formula);
                                    edit->moveCursor(QTextCursor::End);
                                    edit->setFocus();
                                });
                        });

                /* The reference, at the tab it was left at: a window of its
                 * own, which stays open beside the dialog and the formula
                 * after it. */
                QPushButton *reference = buttonBox->addButton(
                    TR("Dialog", "Formula reference..."),
                    QDialogButtonBox::ActionRole);
                reference->setAutoDefault(false);
                connect(reference, &QPushButton::clicked, qDialog,
                        []() { ui_formulahelp_open(-1); });

                connect(buttonBox, SIGNAL(accepted()), qDialog, SLOT(accept()));
                connect(buttonBox, SIGNAL(rejected()), qDialog, SLOT(reject()));
                dialogLayout->addWidget(buttonBox);
                qDialog->setLayout(dialogLayout);

                /* Within a 720p screen: 1280 by 720, less the taskbar and the
                 * dialog's own title bar and frame -- or the screen this is
                 * on, if that is smaller still, as a 720p one scaled to 125%
                 * is. About half of it wide: a long formula goes on to more
                 * lines rather than across the screen, and the hint under the
                 * bar still fits the longest signature, randsctile's, in its
                 * two lines. The bar grows a line at a time with the formula
                 * until the dialog would pass that height, and scrolls from
                 * there. */
                const QRect screenArea = screen()->availableGeometry();
                const int widest = qMin(1280 - 80, screenArea.width() - 80);
                const int tallest = qMin(720 - 40 - 80, screenArea.height() - 80);
                edit->setPreferredWidth(qMin(560, widest - 140));
                const int others =
                    dialogLayout->sizeHint().height() - edit->sizeHint().height();
                edit->setTallest(qMax(tallest - others,
                                      3 * QFontMetrics(edit->font()).lineSpacing()));
                qDialog->setMaximumWidth(widest);
                qDialog->adjustSize(); // this is sometimes too high in WASM, FIXME, maybe Qt6 bug?

                /* Shrinking as well as growing: the layout only ever raises a
                 * window to its minimum, so a formula that loses a line would
                 * leave the dialog a line too tall. */
                connect(edit->document()->documentLayout(),
                        &QAbstractTextDocumentLayout::documentSizeChanged,
                        qDialog, [qDialog](const QSizeF &) {
                            QTimer::singleShot(0, qDialog, [qDialog]() {
                                qDialog->resize(qDialog->width(),
                                                qDialog->sizeHint().height());
                            });
                        });

                /* The history is written here, where a formula is chosen, and
                 * not by the usrform command, which every position and every
                 * render that holds a user formula runs as well. */
                connect(qDialog, &QDialog::accepted, qDialog,
                        [=](void){
                            /* OK on an empty bar takes the faint formula,
                             * as Tab would, rather than no formula at all. */
                            QString formula = edit->toPlainText();
                            if (formula.trimmed().isEmpty() && !used.isEmpty())
                                formula = used.first();
                            formula_history_add(formula);
                            chosen = true;
                            param->dstring = strdup(formula.toUtf8());
                            menuActivate(item, param);
                        });
                qDialog->open();
                edit->setFocus();
                break;
            }
            case DIALOG_CHOICE:
            {
                QDialog *qDialog = new QDialog(this);
                qDialog->setWindowTitle(item->name);
                QBoxLayout *dialogLayout = new QBoxLayout(QBoxLayout::TopToBottom, qDialog);

                QComboBox *combo = new QComboBox(this);
                QString label(dialog->question);
                combo->setObjectName(label);

                const char **str = (const char **)dialog->defstr;
                for (int j = 0; str[j] != NULL; j++)
                    combo->addItem(TR("Dialog", str[j]));
                combo->setCurrentIndex(dialog->defint);
                QFormLayout *formLayout = new QFormLayout();
                formLayout->addRow(label, combo);
                dialogLayout->addLayout(formLayout);

                QDialogButtonBox *buttonBox =
                    new QDialogButtonBox((QDialogButtonBox::Ok | QDialogButtonBox::Cancel),
                                         Qt::Horizontal, qDialog);

                connect(buttonBox, SIGNAL(accepted()), qDialog, SLOT(accept()));
                connect(buttonBox, SIGNAL(rejected()), qDialog, SLOT(reject()));
                dialogLayout->addWidget(buttonBox);
                qDialog->setLayout(dialogLayout);
                qDialog->adjustSize(); // this is sometimes too high in WASM, FIXME, maybe Qt6 bug?

                connect(qDialog, &QDialog::accepted, qDialog,
                        [=](void){
                            QComboBox *selected = qDialog->findChild<QComboBox *>(label);
                            param->dint = selected->currentIndex();
                            menuActivate(item, param);
                        });
                qDialog->open();
                break;
            }
            default:
            {
                CustomDialog customDialog(uih, item, dialog, this);
                if (customDialog.exec() == QDialog::Accepted)
                    menuActivate(item, customDialog.parameters());
            }
        }
    }
}

#ifdef __wasm
#define STATUS_VIA_STDOUT
//#define STATUS_VIA_PROGRESSBAR
#else
#define STATUS_VIA_PROGRESSBAR
// #define STATUS_VIA_WINDOWTITLE
#endif

QProgressDialog *qProgressDialog;
int progress = 0;
void MainWindow::showStatus(const char *text)
{
// This is not working properly, maybe because of a missing QTimer event/setting.
#ifdef STATUS_VIA_UIH_MESSAGE
    if (uih != NULL) {
        uih_message(uih, text);
        uih_updatestatus(uih);
    }
#endif

#ifdef STATUS_VIA_WINDOWTITLE
    if (strlen(text))
        setWindowTitle(QString(XaoS_NAME).append(" - ").append(text));
    else
        setWindowTitle(XaoS_NAME);
#endif

#ifdef STATUS_VIA_STDOUT
    std::cout << "STATUS: " << text << "\n";
#endif

// This feature is experimental. It works natively but not in WASM.
#ifdef STATUS_VIA_PROGRESSBAR
    bool newProgress = (qProgressDialog == NULL);
    if (QString(text) == "") {
            if (!newProgress) {
                qProgressDialog->close();
                progress = 0;
                return;
            }
    }

    if (newProgress) {
        qProgressDialog = new QProgressDialog(this);
        /* This window reports, it does not ask. Shown the ordinary way it
         * becomes the active window and takes the keyboard with it, so
         * every key pressed while a calculation is running -- z to
         * interrupt it above all -- went to a progress bar that has no use
         * for keys, and the calculation carried on. One had to click back
         * on the fractal first, which is a poor thing to ask of someone
         * trying to stop what they are looking at.
         *
         * WA_ShowWithoutActivating is what keeps the fractal window active
         * when this one appears. The event filter covers the other way in:
         * if it is clicked on anyway, its keys are handed to the window
         * they were meant for. */
        qProgressDialog->setWindowModality(Qt::NonModal);
        qProgressDialog->setAttribute(Qt::WA_ShowWithoutActivating);
        qProgressDialog->setFocusPolicy(Qt::NoFocus);
        qProgressDialog->installEventFilter(this);
    } else {
        qProgressDialog->setValue(progress);
        qProgressDialog->setMinimumDuration(0);
        QString t = QString(text).trimmed();
        if (t.endsWith("%")) {
                progress = t.right(6).left(5).toDouble(); // save the percentage
                // std::cout << "t=" << t.toStdString() << " progress=" << progress << "\n";
                t = t.left(t.length()-6); // remove the percentage
        }

        qProgressDialog->setCancelButton(NULL);
        qProgressDialog->setWindowTitle(t);
        if (progress < 100) {
                progress++;
        }
        else {
                progress=0;
        }
    }

    if (newProgress) {
        qProgressDialog->show();
    }
#endif
}

void MainWindow::sharesKeys(QWidget *window)
{
    window->installEventFilter(this);
    for (QWidget *part : window->findChildren<QWidget *>())
        part->installEventFilter(this);
}

/* Whether a key pressed in a window that shares them is the picture's. A name
 * being typed never gets here: its editor comes and goes, and takes its keys
 * itself. */
static bool forThePicture(QObject *part, const QKeyEvent *key)
{
    /* with these held it is a shortcut of the menus, and has its own way */
    if (key->modifiers() &
        (Qt::ControlModifier | Qt::AltModifier | Qt::MetaModifier))
        return false;
    const bool number = qobject_cast<QAbstractSpinBox *>(part) != nullptr;
    const bool slides = qobject_cast<QAbstractSlider *>(part) != nullptr;
    const bool chooses = qobject_cast<QAbstractItemView *>(part) != nullptr ||
                         qobject_cast<QComboBox *>(part) != nullptr;
    switch (key->key()) {
        case Qt::Key_Left:
        case Qt::Key_Right:
            return !number && !slides;
        case Qt::Key_Up:
        case Qt::Key_Down:
            return !number && !slides && !chooses;
        default:
            break;
    }
    /* a space ticks and presses what it is on */
    const QString text = key->text();
    if (text.isEmpty() || !text[0].isPrint() || text[0].isSpace())
        return false;
    return !number || !(text[0].isDigit() || QString("+-.,").contains(text[0]));
}

/* Keys typed at the progress window belong to the fractal: it is a
 * read-out of a calculation, and the keys one reaches for while a
 * calculation is running are the ones that steer or stop it. Passing them
 * on rather than letting the dialog swallow them also means Escape no
 * longer closes a window that has nothing to cancel. */
bool MainWindow::eventFilter(QObject *object, QEvent *event)
{
    if (object == qProgressDialog) {
        if (event->type() == QEvent::KeyPress) {
            keyPressEvent(static_cast<QKeyEvent *>(event));
            return true;
        }
        if (event->type() == QEvent::KeyRelease) {
            keyReleaseEvent(static_cast<QKeyEvent *>(event));
            return true;
        }
    } else if (event->type() == QEvent::KeyPress ||
               event->type() == QEvent::KeyRelease) {
        QKeyEvent *key = static_cast<QKeyEvent *>(event);
        if (forThePicture(object, key)) {
            if (event->type() == QEvent::KeyPress)
                keyPressEvent(key);
            else
                keyReleaseEvent(key);
            return true;
        }
    }
    return QMainWindow::eventFilter(object, event);
}

int MainWindow::mouseButtons()
{
    int mouseButtons = 0;
    if (m_keyboardModifiers & Qt::ShiftModifier) {
        // Shift key makes left and right buttons emulate middle button
        if (m_mouseButtons & (Qt::LeftButton | Qt::RightButton))
            mouseButtons |= BUTTON2;
    } else {
        // Otherwise, mouse buttons map normally
        if (m_mouseButtons & Qt::LeftButton)
            mouseButtons |= BUTTON1;
        if (m_mouseButtons & Qt::MiddleButton)
            mouseButtons |= BUTTON2;
        if (m_mouseButtons & Qt::RightButton)
            mouseButtons |= BUTTON3;
    }
    // handle mouse wheel operations
    if (m_mouseWheel > 0)
        mouseButtons |= BUTTON1;
    if (m_mouseWheel < 0)
        mouseButtons |= BUTTON3;
    if (m_mouseWheel != 0) {
        timespec timenow;
        clock_gettime(CLOCK_REALTIME, &timenow);
        long elapsed = timenow.tv_sec * 1.0e9 + timenow.tv_nsec -
                       wheeltimer.tv_sec * 1.0e9 - wheeltimer.tv_nsec;
        if (elapsed > 1.0e9) // timing is hardcoded here
            m_mouseWheel = 0;
    }
    return mouseButtons;
}

int MainWindow::keyCombination() { return m_keyCombination; }

void MainWindow::mousePressEvent(QMouseEvent *event)
{
    m_mouseButtons = event->buttons();
}

void MainWindow::mouseReleaseEvent(QMouseEvent *event)
{
    m_mouseButtons = event->buttons();
}

void MainWindow::wheelEvent(QWheelEvent *event)
{
    m_mouseWheel = event->angleDelta().y();
    clock_gettime(CLOCK_REALTIME, &wheeltimer);
}

void MainWindow::keyPressEvent(QKeyEvent *event)
{
    m_keyboardModifiers = event->modifiers();

    switch (event->key()) {
        case Qt::Key_Left:
            m_keyCombination |= KEYLEFT;
            break;
        case Qt::Key_Right:
            m_keyCombination |= KEYRIGHT;
            break;
        case Qt::Key_Up:
            m_keyCombination |= KEYUP;
            break;
        case Qt::Key_Down:
            m_keyCombination |= KEYDOWN;
            break;
        default:
            if (!event->text().isEmpty())
                processKey(event->text().toUtf8()[0]);
            else
                event->ignore();
    }
}

void MainWindow::keyReleaseEvent(QKeyEvent *event)
{
    m_keyboardModifiers = event->modifiers();

    switch (event->key()) {
        case Qt::Key_Left:
            m_keyCombination &= ~KEYLEFT;
            break;
        case Qt::Key_Right:
            m_keyCombination &= ~KEYRIGHT;
            break;
        case Qt::Key_Up:
            m_keyCombination &= ~KEYUP;
            break;
        case Qt::Key_Down:
            m_keyCombination &= ~KEYDOWN;
            break;
        default:
            event->ignore();
    }
}

#ifndef Q_OS_MACOS

void MainWindow::showFullScreen()
{
    menuBarRef->setParent(centralWidget());
    QMainWindow::showFullScreen();
}

void MainWindow::showNormal()
{
    setMenuBar(menuBarRef);
    menuBarRef->show();
    QMainWindow::showNormal();
}

void MainWindow::mouseMoveEvent(QMouseEvent *event)
{
    if (isFullScreen()) {
        if (event->pos().y() < menuBarRef->sizeHint().height())
            menuBarRef->show();
        else
            menuBarRef->hide();
    }
}
#endif

void MainWindow::resizeEvent(QResizeEvent * /*event*/)
{
#ifndef Q_OS_MACOS
    if (isFullScreen())
        menuBarRef->resize(size().width(), menuBarRef->sizeHint().height());
#endif
    shouldResize = true;
}
