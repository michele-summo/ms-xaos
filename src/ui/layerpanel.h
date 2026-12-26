#ifndef LAYERPANEL_H
#define LAYERPANEL_H

#include <QWidget>
#include <functional>

#include "xmenu.h"

struct uih_context;
class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QFormLayout;
class QGroupBox;
class QListWidget;
class QListWidgetItem;
class QPushButton;
class QSlider;
class QSpinBox;
class QToolButton;

/* The layers, in a window that floats over the picture and stays out of its
 * way: it is shown and put away from the View menu, or closed by its own
 * button.
 *
 * It keeps nothing itself. What it shows is read from the context whenever
 * that says the layers have changed, and what is done in it is one of the
 * commands a position is made of, run as the menu runs them: so each is a
 * step of the undo history, and waits for a calculation as a menu item does. */
class LayerPanel : public QWidget
{
    Q_OBJECT
  public:
    typedef std::function<void(const menuitem *, dialogparam *)> Runner;
    typedef std::function<void(const char *)> Opener;

    /* run is given a command and its parameters, which it frees; open opens
     * the dialog of one. */
    LayerPanel(struct uih_context *uih, Runner run, Opener open,
               QWidget *parent);

    /* The layers are not what they were: looked at again once whoever is
     * changing them, which may be this panel, is done. */
    void changed();

  private:
    struct uih_context *uih;
    Runner run;
    Opener open;
    bool filling = false, waiting = false;

    QListWidget *list;
    QToolButton *up, *down;
    QPushButton *remove, *background;
    QSlider *opacity;
    QSpinBox *percent;
    QComboBox *blend;
    QCheckBox *own, *transparent;
    /* what a layer that shifts a palette moves, there only for one that does */
    QFormLayout *form;
    QComboBox *target;
    QDoubleSpinBox *multiplier;

    /* A number and a slider beside it, that go together. */
    struct Dial {
        QSlider *slider;
        QDoubleSpinBox *number;
        std::function<int(double)> place;
        std::function<double(int)> value;
        void show(double value);
    };
    QGroupBox *light;
    Dial exposure, contrast, saturation;
    QCheckBox *remember;
    Dial makeDial(int least, int most, std::function<int(double)> place,
                  std::function<double(int)> value, int decimals, double step);

    void fill();
    /* The layer a row stands for, counted from one as the commands do, and
     * the other way. */
    int layerOf(int row) const;
    int rowOf(int layer) const;
    int current() const;

    void command(const char *name, std::initializer_list<int> numbers);
    void add(int kind);
    void set(int layer, const QString &name, bool visible, int opacity,
             int blend);
    void itemChanged(QListWidgetItem *item);
    void settingsChanged();
    void shiftChanged();
    void lightChanged();
    void chooseBackground();
};

#endif /* LAYERPANEL_H */
