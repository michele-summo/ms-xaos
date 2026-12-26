#include <QtWidgets>
#include "config.h"
#include "filter.h"
#include "grlib.h"
#include "xio.h"
#include "misc-f.h"
#include "trapimage.h"
#include "i18n.h"

void rgbtohex (int r, int g, int b, char color[6]) {
    QColor rgb(r, g, b);
    QString hex = rgb.name();
    hex.remove(0, 1);
    strcpy(color, hex.toStdString().c_str());
}

void hextorgb (char *hexcolor, rgb_t color) {
    QString hexa = hexcolor;
    hexa.push_front('#');
    QColor hex(hexa);
    QColor rgb = hex.toRgb();
    color[0] = rgb.red();
    color[1] = rgb.green();
    color[2] = rgb.blue();
}

static QFont getFont(void *font) {
    if (font)
        return *reinterpret_cast<QFont *>(font);
    else
        return QFont(QApplication::font().family(), 12);
}

/* The first line of text, up to a newline. Taken from text as it stands: it
 * used to be copied into a BUFSIZ buffer on the stack, which is 512 bytes with
 * MinGW, and a user formula shown as a message is as long as it was typed --
 * a longer one overwrote the stack and crashed. */
static QString firstLine(const char *text)
{
    return QString::fromUtf8(text, strcspn(text, "\n"));
}

int xprint(struct image *image, void *font, int x, int y,
           const char *text, int fgcolor, int bgcolor, int mode)
{
    const QString line = firstLine(text);

    QImage *qimage = reinterpret_cast<QImage **>(image->data)[image->currimage];
    QFontMetrics metrics(getFont(font), qimage);
    QPainter painter(qimage);
    painter.setFont(getFont(font));

    if (mode == TEXT_PRESSED) {
        painter.setPen(fgcolor);
        painter.drawText(x + 1, y + 1 + metrics.ascent(), line);
    } else {
        painter.setPen(bgcolor);
        painter.drawText(x + 1, y + 1 + metrics.ascent(), line);
        painter.setPen(fgcolor);
        painter.drawText(x, y + metrics.ascent(), line);
    }

    return strcspn(text, "\n");
}

/* Text metrics depend on the device they are taken for, so these have to be
 * taken for the image the text is going to be drawn on -- which is what
 * xprint above does. Measuring with no device at all describes a different
 * string than the one that gets painted, and the two disagree by the display
 * scaling factor, so raising the Windows text size above 100% is what makes
 * it show.
 *
 * It matters more than a misplaced label, because these are also what an
 * overlay's rectangle is built from, and that rectangle is the area saved
 * before the overlay is drawn and put back when it goes. Anything painted
 * outside it is never restored: it stays in the frame, which is the one the
 * zoom engine reuses rows from, and gets stretched across the image. */
static QFontMetrics imageMetrics(struct image *image, void *font)
{
    if (image != NULL && image->data != NULL) {
        QImage *qimage =
            reinterpret_cast<QImage **>(image->data)[image->currimage];
        if (qimage != NULL)
            return QFontMetrics(getFont(font), qimage);
    }
    return QFontMetrics(getFont(font));
}

int xtextwidth(struct image *image, void *font, const char *text)
{
    const QString line = firstLine(text);

    QFontMetrics metrics = imageMetrics(image, font);
    /* Glyphs can reach past the pen advance, and xprint draws the string a
     * second time a pixel to the right for its shadow, so the area claimed
     * has to be wide enough for both. */
    QRect ink = metrics.boundingRect(line);
    int right = metrics.horizontalAdvance(line);
    if (ink.x() + ink.width() > right)
        right = ink.x() + ink.width();
    return right + 2;
}

int xtextheight(struct image *image, void *font)
{
    QFontMetrics metrics = imageMetrics(image, font);
    /* Two rather than one, for the same shadow, drawn a pixel down. */
    return metrics.height() + 2;
}

int xtextcharw(struct image *image, void *font, const char c)
{
    QFontMetrics metrics = imageMetrics(image, font);
    return metrics.horizontalAdvance(c);
}

// Saves the image as png, with the xpf data in a text chunk, or, when the
// name ends in .webp, as lossless WebP, which has no place for the xpf data
const char *writeimage(xio_constpath filename, const struct image *image,
                       xio_file xpf_data, int alpha)
{
    QImage *qimage = reinterpret_cast<QImage **>(image->data)[image->currimage];
    /* The same pixels, the spare byte read as what the layers leave there. */
    QImage clear;
    if (alpha) {
        clear = QImage(qimage->constBits(), qimage->width(), qimage->height(),
                       qimage->bytesPerLine(),
                       QImage::Format_ARGB32_Premultiplied)
                    .convertToFormat(QImage::Format_ARGB32);
        qimage = &clear;
    }
    if (QString(filename).endsWith(".webp", Qt::CaseInsensitive)) {
        if (!QImageWriter::supportedImageFormats().contains("webp"))
            return TR("Error", "This build of XaoS cannot write WebP images: "
                               "the Qt Image Formats module is missing");
        QImageWriter writer(filename, "webp");
        /* Qt's WebP plugin compresses losslessly at quality 100. */
        writer.setQuality(100);
        if (!writer.write(*qimage))
            return TR("Error", "Could not save the image");
        return NULL;
    }
    if(xpf_data != NULL){
        QString xpf_chunk = xio_getstring(xpf_data);
        qimage->setText("Metadata", xpf_chunk);
    }
    if(!qimage->save(filename))
        return "Invalid file extension";
    return NULL;
}

static bool isdrawing(const QByteArray &format)
{
    return format.startsWith("svg");
}

/* Whether what an SVG refers to is in it: another part of it, or a picture
 * written out in place, which is not one more SVG that could refer further. */
static bool within(const QString &reference)
{
    const QString r = reference.trimmed();
    if (r.isEmpty() || r.startsWith('#'))
        return true;
    if (!r.startsWith("data:"))
        return false;
    const qsizetype comma = r.indexOf(',');
    QByteArray data = r.mid(comma + 1).toLatin1();
    data = r.left(comma).contains("base64")
               ? QByteArray::fromBase64(data)
               : QByteArray::fromPercentEncoding(data);
    QBuffer buffer(&data);
    const QByteArray format = QImageReader(&buffer).format();
    return comma > 0 && !format.isEmpty() && !isdrawing(format);
}

/* An SVG without what it would fetch from elsewhere. Qt opens the files that
 * its pictures and its style sheets name, wherever they are, and a position
 * that brings an SVG may come from anyone. Empty if it is not one. */
static QByteArray drawingalone(const QByteArray &svg)
{
    QByteArray alone;
    QXmlStreamReader in(svg);
    QXmlStreamWriter out(&alone);
    /* names as they are written: Qt looks for "xlink:href" */
    in.setNamespaceProcessing(false);
    while (!in.atEnd()) {
        switch (in.readNext()) {
            case QXmlStreamReader::StartElement:
                out.writeStartElement(in.qualifiedName().toString());
                for (const QXmlStreamAttribute &a : in.attributes()) {
                    const QString name = a.qualifiedName().toString();
                    if ((name == "href" || name.endsWith(":href")) &&
                        !within(a.value().toString()))
                        continue;
                    out.writeAttribute(name, a.value().toString());
                }
                break;
            case QXmlStreamReader::EndElement:
                out.writeEndElement();
                break;
            case QXmlStreamReader::Characters:
                out.writeCharacters(in.text().toString());
                break;
            default:
                /* the instructions, a style sheet among them; the entities
                 * have been put in their places */
                break;
        }
    }
    return in.hasError() ? QByteArray() : alone;
}

int decodetrapimage(const unsigned char *bytes, size_t nbytes, int longest,
                    int *width, int *height, unsigned char **rgba)
{
    QByteArray array =
        QByteArray::fromRawData((const char *)bytes, (qsizetype)nbytes);
    QBuffer buffer(&array);
    QImageReader reader(&buffer);
    const bool drawing = isdrawing(reader.format());
    QImage image;
    if (drawing) {
        QByteArray alone = drawingalone(array);
        QBuffer inside(&alone);
        QImageReader draw(&inside, "svg");
        const QSize own = draw.size();
        if (alone.isEmpty() || own.isEmpty())
            return 0;
        const double side = qMax(own.width(), own.height());
        if (longest <= 0)
            longest = qMin(side, (double)TRAPIMAGE_DRAWN);
        draw.setScaledSize(QSize(qMax(1, qRound(own.width() / side * longest)),
                                 qMax(1, qRound(own.height() / side * longest))));
        /* the size is the user's to choose, and not the file's */
        const int limit = QImageReader::allocationLimit();
        QImageReader::setAllocationLimit(0);
        image = draw.read();
        QImageReader::setAllocationLimit(limit);
    } else {
        /* a photograph the way up it was taken */
        reader.setAutoTransform(true);
        image = reader.read();
    }
    if (image.isNull())
        return 0;
    if (!drawing &&
        (image.width() > TRAPIMAGE_LARGEST || image.height() > TRAPIMAGE_LARGEST))
        image = image.scaled(TRAPIMAGE_LARGEST, TRAPIMAGE_LARGEST,
                             Qt::KeepAspectRatio, Qt::SmoothTransformation);
    image.convertTo(QImage::Format_RGBA8888_Premultiplied);
    if (image.isNull())
        return 0;
    const size_t line = (size_t)image.width() * 4;
    *rgba = (unsigned char *)malloc(line * image.height());
    if (*rgba == NULL)
        return 0;
    for (int y = 0; y < image.height(); y++)
        memcpy(*rgba + line * y, image.constScanLine(y), line);
    *width = image.width();
    *height = image.height();
    return drawing ? 2 : 1;
}

// Reads png image and xpf associated data
const char* readpng(xio_constpath filename)
{
    QImageReader reader(filename);
    const QImage xaos_image = reader.read();
    QString xpf_chunk = xaos_image.text("Metadata");
    const char *xpf_data = NULL;
    if(xpf_chunk != QString() or !xpf_chunk.isEmpty())
        xpf_data = mystrdup(xpf_chunk.toStdString().c_str());
    return xpf_data;
}

static void freeImage(struct image *img)
{
    free(img);
}

struct image *create_image_qt(int width, int height, struct palette *palette,
                              float pixelwidth, float pixelheight)
{
    QImage **data = new QImage *[2];
    data[0] = new QImage(width, height, QImage::Format_RGB32);
    data[1] = new QImage(width, height, QImage::Format_RGB32);
    struct image *img = create_image_cont(
        width, height, data[0]->bytesPerLine(), 2, data[0]->bits(),
        data[1]->bits(), palette, NULL, 0, pixelwidth, pixelheight);
    if (!img) {
        delete data[0];
        delete data[1];
        delete[] data;
        return NULL;
    }
    img->data = data;
    img->free = freeImage;
    return img;
}

void overlayGrid(uih_context *c, int fgcolor)
{
    struct image* image = c->image;
    QImage *qimage = reinterpret_cast<QImage **>(image->data)[image->currimage];
    QPainter painter(qimage);
    QPen pen;
    pen.setColor(fgcolor);
    pen.setWidth(2);
    painter.setPen(pen);

    //Find fractal origin (0,0)
    long long int x1 = (0 - c->fcontext->rs.nc) /
        (c->fcontext->rs.mc - c->fcontext->rs.nc) *
        c->zengine->image->width;
    long long int y1 = (0 - c->fcontext->rs.ni) /
        (c->fcontext->rs.mi - c->fcontext->rs.ni) *
        c->zengine->image->height;

    /* FIXME Support greater zoom*/
    double currzoom =
        (c->fcontext->currentformula->v.rr) / (c->fcontext->s.rr);
    if(currzoom > 100000){
        uih_error(c, TR("Error", "Cartesian grid not supported on zoom > 100000x"));
        uih_message(c, TR("Message", "Re-enable after zooming out"));
        uih_cartesiangrid(c);
    }

    // Find next coordinate (1,1)
    long long int x2 = (1 - c->fcontext->rs.nc) /
        (c->fcontext->rs.mc - c->fcontext->rs.nc) *
        c->zengine->image->width;
    long long int y2 = (1 - c->fcontext->rs.ni) /
        (c->fcontext->rs.mi - c->fcontext->rs.ni) *
        c->zengine->image->height;

    // Find current zoom level
    long double rr = c->fcontext->s.rr/10.0;
    long double counter=0;
    while(rr<1){
        rr*=10;
        counter++;
    }

    // Set step size
    long double xinterval = x2-x1;
    long double yinterval = y2-y1;
    long double xstep = xinterval/pow(10.0, counter - 1);
    long double ystep = yinterval/pow(10.0, counter - 1);

    // Do Not draw smaller coordinates if step size is too low
    // Draw Boundary Boxes
    if(xstep > 1 and ystep > 1){
        for(long double i=x1; i<=image->width; i+=xstep*10){
            painter.drawLine(i, 0, i, image->height);
        }
        for(long double i=x1; i>=0; i-=xstep*10){
            painter.drawLine(i, 0, i, image->height);
        }
        for(long double i=y1; i<=image->height; i+=ystep*10){
            painter.drawLine(0, i, image->width, i);
        }
        for(long double i=y1; i>=0; i-=ystep*10){
            painter.drawLine(0, i, image->width, i);
        }
    }

    pen.setWidth(1);
    pen.setStyle(Qt::DashLine);
    painter.setPen(pen);

    // Draw grid boxes
    if(xstep > 1 and ystep > 1){
        for(long double i=x1; i<=image->width; i+=xstep){
            painter.drawLine(i, 0, i, image->height);
        }
        for(long double i=x1; i>=0; i-=xstep){
            painter.drawLine(i, 0, i, image->height);
        }
        for(long double i=y1; i<=image->height; i+=ystep){
            painter.drawLine(0, i, image->width, i);
        }
        for(long double i=y1; i>=0; i-=ystep){
            painter.drawLine(0, i, image->width, i);
        }
    }
    return;
}
