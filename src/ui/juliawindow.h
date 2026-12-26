#ifndef JULIAWINDOW_H
#define JULIAWINDOW_H

#include <QElapsedTimer>
#include <QImage>
#include <QPoint>
#include <QWidget>
#include <functional>

#include "config.h"

struct uih_context;
struct palette;

/* The Julia set of the point under the pointer, in a window of its own beside
 * the picture: nothing of it is in the picture, nor in what is saved or
 * rendered. */
class JuliaWindow : public QWidget
{
    Q_OBJECT
  public:
    JuliaWindow(struct uih_context *uih, std::function<void()> closed,
                QWidget *parent);
    ~JuliaWindow() override;
    QSize sizeHint() const override;
    /* From the program's loop, whenever the picture is at rest, with where the
     * pointer is on it: draws the set again if the point or the picture has
     * changed. It never takes long: while the point moves it is as coarse as
     * it has to be to follow, and once it rests it is drawn as fine as the
     * window, a few rows each time. */
    void follow(QPoint pointer, bool inside);

  protected:
    void paintEvent(QPaintEvent *event) override;
    void closeEvent(QCloseEvent *event) override;

  private:
    void begin(int coarseness);
    void draw(int rows);
    void drawall(int coarseness);
    bool colours();

    struct uih_context *uih;
    std::function<void()> closed;
    /* what is shown, and the finer one being drawn a few rows at a time */
    QImage picture, finer;
    int rows = 0, finercoarse = 0;
    struct palette *palette = nullptr;
    QPoint last = QPoint(-1, -1);
    bool pointed = false;
    /* what the picture is of */
    number_t re = 0, im = 0, seedre = 0, seedim = 0;
    int version = -1, paletteversion = -1;
    QSize size_drawn;
    /* how many of the window's pixels a side go to one of the picture's, and
     * what one of those took, in milliseconds */
    int coarse = 0;
    double cost = 0;
    QElapsedTimer rested;
};

#endif /* JULIAWINDOW_H */
