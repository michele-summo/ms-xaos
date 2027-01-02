#include "juliawindow.h"

#include <QCloseEvent>
#include <QPainter>

#include "filter.h"
#include "fractal.h"
#include "i18n.h"
#include "juliaview.h"
#include "layers.h"
#include "ui_helper.h"

/* What one turn may take, in milliseconds, and how long the point has rested
 * when the finer picture is begun. */
#define MOVING 25
#define REST 120
/* The coarsest: a side of the pixels. */
#define COARSEST 16

JuliaWindow::JuliaWindow(struct uih_context *context,
                         std::function<void()> closing, QWidget *parent)
    : QWidget(parent, Qt::Tool), uih(context), closed(closing)
{
    setWindowTitle(TR("Menu", "Fast julia mode"));
    setAttribute(Qt::WA_OpaquePaintEvent);
    setAttribute(Qt::WA_ShowWithoutActivating);
    setMinimumSize(80, 80);
    seedre = re = uih->fcontext->pre;
    seedim = im = uih->fcontext->pim;
    rested.start();
}

JuliaWindow::~JuliaWindow()
{
    if (palette != nullptr)
        destroypalette(palette);
}

QSize JuliaWindow::sizeHint() const { return QSize(320, 320); }

/* The palette of the first layer, as it is now; whether there is one. */
bool JuliaWindow::colours()
{
    struct paletterecipe recipe;
    if (!(uih->image->palette->type & TRUECOLOR))
        return false;
    if (uih->layers == NULL || uih->layers->active == 0)
        uih_getrecipe(uih, &recipe);
    else
        recipe = uih->recipes[0];
    if (palette != nullptr)
        destroypalette(palette);
    palette = newrecipepalette(uih->image->palette, &recipe);
    return palette != nullptr;
}

void JuliaWindow::begin(int coarseness)
{
    const QSize all = size() * devicePixelRatioF();
    finer = QImage(qMax(1, all.width() / coarseness),
                   qMax(1, all.height() / coarseness), QImage::Format_RGB32);
    finercoarse = coarseness;
    rows = 0;
}

/* The next few rows of the finer picture, which is shown when it is whole. */
void JuliaWindow::draw(int more)
{
    if (finer.isNull())
        return;
    struct image *image = create_image_cont(
        finer.width(), finer.height(), (int)finer.bytesPerLine(), 1,
        finer.bits(), NULL, palette, NULL, 0, uih->image->pixelwidth,
        uih->image->pixelheight);
    if (image == NULL)
        return;
    more = qBound(1, more, finer.height() - rows);
    QElapsedTimer timer;
    timer.start();
    julia_draw(uih->fcontext, re, im, image, rows, rows + more);
    cost = (double)timer.nsecsElapsed() / 1e6 / ((double)finer.width() * more);
    destroy_image(image);
    rows += more;
    if (rows == finer.height()) {
        picture = finer;
        coarse = finercoarse;
        finer = QImage();
        update();
    }
}

void JuliaWindow::drawall(int coarseness)
{
    begin(coarseness);
    draw(finer.height());
}

void JuliaWindow::follow(QPoint pointer, bool inside)
{
    const struct fractal_context *f = uih->fcontext;
    /* the last of the two to move: the seed a file sets, or the pointer */
    if (f->pre != seedre || f->pim != seedim) {
        seedre = f->pre;
        seedim = f->pim;
        pointed = false;
    }
    if (pointer != last && !uih->play) {
        last = pointer;
        pointed = inside;
    }
    number_t x = re, y = im;
    if (pointed)
        uih_pointat(uih, last.x(), last.y(), &x, &y);
    else if (coarse == 0 || uih->play)
        x = seedre, y = seedim;

    const bool recoloured = version != f->version ||
                            paletteversion != uih->image->palette->version;
    if (recoloured) {
        if (!colours())
            return;
        version = f->version;
        paletteversion = uih->image->palette->version;
    }
    const double pixels = (double)width() * height() * devicePixelRatioF() *
                          devicePixelRatioF();
    if (recoloured || x != re || y != im || size() != size_drawn ||
        coarse == 0) {
        re = x;
        im = y;
        size_drawn = size();
        /* what another formula takes is not known until it is tried */
        if (recoloured || coarse == 0)
            drawall(COARSEST);
        int by = 1;
        while (by < COARSEST && cost * pixels / (by * by) > MOVING)
            by++;
        if (!(recoloured && by == COARSEST))
            drawall(by);
        rested.restart();
    } else if (coarse > 1 && rested.elapsed() > REST) {
        if (finer.isNull())
            begin(1);
        draw((int)qMin(MOVING / qMax(cost * finer.width(), 1e-6), 1e6));
    }
}

void JuliaWindow::paintEvent(QPaintEvent *)
{
    QPainter painter(this);
    painter.setRenderHint(QPainter::SmoothPixmapTransform, coarse > 1);
    if (picture.isNull())
        painter.fillRect(rect(), Qt::black);
    else
        painter.drawImage(rect(), picture);
}

void JuliaWindow::closeEvent(QCloseEvent *event)
{
    event->accept();
    closed();
}
