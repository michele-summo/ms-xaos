#include <QtWidgets>
#include <cmath>

#include "layerpanel.h"
#include "config.h"
#include "filter.h"
#include "fractal.h"
#include "layers.h"
#include "ui_helper.h"
#include "i18n.h"

static QString nameOf(const struct fractal_layers *l, int i)
{
    if (l->layer[i].name[0])
        return QString::fromUtf8(l->layer[i].name);
    return QString::asprintf(TR("Layers", "Layer %i"), i + 1);
}

void LayerPanel::Dial::show(double v)
{
    const QSignalBlocker quietNumber(number), quietSlider(slider);
    number->setValue(v);
    if (!slider->isSliderDown())
        slider->setValue(place(v));
}

/* The picture waits for the slider to be let go, as it does for the opacity. */
LayerPanel::Dial LayerPanel::makeDial(int least, int most,
                                      std::function<int(double)> place,
                                      std::function<double(int)> value,
                                      int decimals, double step)
{
    Dial d = {new QSlider(Qt::Horizontal, this), new QDoubleSpinBox(this),
              place, value};
    d.slider->setRange(least, most);
    d.number->setDecimals(decimals);
    d.number->setRange(value(least), value(most));
    d.number->setSingleStep(step);
    d.number->setKeyboardTracking(false);
    connect(d.slider, &QSlider::valueChanged, this, [this, d](int at) {
        if (filling)
            return;
        const QSignalBlocker quiet(d.number);
        d.number->setValue(d.value(at));
        if (!d.slider->isSliderDown())
            lightChanged();
    });
    connect(d.slider, &QSlider::sliderReleased, this,
            &LayerPanel::lightChanged);
    connect(d.number, &QDoubleSpinBox::valueChanged, this, [this, d](double v) {
        if (filling)
            return;
        const QSignalBlocker quiet(d.slider);
        d.slider->setValue(d.place(v));
        lightChanged();
    });
    return d;
}

LayerPanel::LayerPanel(struct uih_context *c, Runner r, Opener o,
                       QWidget *parent)
    : QWidget(parent, Qt::Tool), uih(c), run(r), open(o)
{
    setWindowTitle(TR("Layers", "Layers"));
    /* it comes up beside the picture and not in place of it */
    setAttribute(Qt::WA_ShowWithoutActivating);
    setAttribute(Qt::WA_QuitOnClose, false);

    QVBoxLayout *all = new QVBoxLayout(this);

    list = new QListWidget(this);
    list->setObjectName("layers");
    list->setEditTriggers(QAbstractItemView::DoubleClicked |
                          QAbstractItemView::EditKeyPressed);
    list->setToolTip(TR("Layers",
                        "The layers, the highest first. The one selected is "
                        "the one the menus work on; the tick shows and hides "
                        "it, a double click renames it."));
    all->addWidget(list, 1);

    QHBoxLayout *buttons = new QHBoxLayout();
    QPushButton *addShared = new QPushButton(TR("Layers", "Add"), this);
    addShared->setToolTip(
        TR("Layers", "A new layer that shares the calculation: another "
                     "coloring of the same fractal, at almost no cost."));
    QPushButton *addOwn = new QPushButton(TR("Layers", "Add independent"), this);
    addOwn->setToolTip(
        TR("Layers", "A new layer with a calculation of its own: another "
                     "formula, other iterations. It takes the time of another "
                     "picture."));
    remove = new QPushButton(TR("Layers", "Delete"), this);
    up = new QToolButton(this);
    up->setArrowType(Qt::UpArrow);
    up->setToolTip(TR("Layers", "Move up"));
    down = new QToolButton(this);
    down->setArrowType(Qt::DownArrow);
    down->setToolTip(TR("Layers", "Move down"));
    buttons->addWidget(addShared);
    buttons->addWidget(addOwn);
    buttons->addWidget(remove);
    buttons->addStretch(1);
    buttons->addWidget(up);
    buttons->addWidget(down);
    all->addLayout(buttons);

    form = new QFormLayout();
    QHBoxLayout *opacityRow = new QHBoxLayout();
    opacity = new QSlider(Qt::Horizontal, this);
    opacity->setRange(0, 100);
    percent = new QSpinBox(this);
    percent->setRange(0, 100);
    percent->setSuffix(" %");
    percent->setKeyboardTracking(false);
    opacityRow->addWidget(opacity, 1);
    opacityRow->addWidget(percent);
    form->addRow(TR("Layers", "Opacity:"), opacityRow);
    blend = new QComboBox(this);
    for (int i = 0; layer_blends[i] != NULL; i++)
        blend->addItem(TR("Dialog", layer_blends[i]));
    form->addRow(TR("Dialog", "Blending:"), blend);
    target = new QComboBox(this);
    target->setToolTip(
        TR("Layers", "This layer is not drawn: the brighter it is, the further "
                     "it moves the palette of the one chosen here."));
    form->addRow(TR("Layers", "Layer to shift:"), target);
    multiplier = new QDoubleSpinBox(this);
    multiplier->setRange(-1000, 1000);
    multiplier->setDecimals(3);
    multiplier->setSingleStep(0.25);
    multiplier->setKeyboardTracking(false);
    multiplier->setToolTip(
        TR("Layers", "How far white moves it: 1 is 64 entries of its palette."));
    form->addRow(TR("Dialog", "Multiplier:"), multiplier);
    own = new QCheckBox(TR("Layers", "Calculation of its own"), this);
    form->addRow(own);
    QPushButton *alpha =
        new QPushButton(TR("Layers", "Transparency palette..."), this);
    form->addRow(alpha);
    all->addLayout(form);

    QHBoxLayout *under = new QHBoxLayout();
    background = new QPushButton(TR("Layers", "Background..."), this);
    transparent = new QCheckBox(TR("Layers", "Transparent"), this);
    transparent->setToolTip(
        TR("Layers", "No background: on the screen it is a chequerboard, "
                     "and saved images keep the transparency. An orbit trap "
                     "leaves it to be seen wherever it caught nothing."));
    under->addWidget(background);
    under->addWidget(transparent);
    under->addStretch(1);
    all->addLayout(under);

    light = new QGroupBox(TR("Layers", "Colors as light"), this);
    light->setCheckable(true);
    light->setToolTip(
        TR("Layers", "The layers are blended without being cut at black and at "
                     "white, and what is too dark or too bright to be seen "
                     "comes back with the exposure."));
    QFormLayout *lit = new QFormLayout(light);
    const auto dialRow = [&](const char *label, const Dial &d) {
        QHBoxLayout *row = new QHBoxLayout();
        row->addWidget(d.slider, 1);
        row->addWidget(d.number);
        lit->addRow(label, row);
    };
    const int most = LIGHT_EXPOSURE_MOST;
    exposure = makeDial(
        -4 * most, 4 * most, [](double v) { return (int)std::lround(4 * v); },
        [](int at) { return at / 4.0; }, 2, 0.25);
    exposure.number->setToolTip(
        TR("Layers", "In doublings: 1 is twice the light, -1 half of it."));
    dialRow(TR("Dialog", "Exposure:"), exposure);
    contrast = makeDial(
        1, 200, [](double v) { return (int)std::lround(v); },
        [](int at) { return (double)at; }, 0, 5);
    contrast.number->setSuffix(" %");
    contrast.number->setToolTip(
        TR("Layers", "Below 100 the dark and the bright are drawn together, "
                     "and both can be seen at once."));
    dialRow(TR("Dialog", "Contrast:"), contrast);
    /* none, and then ten steps to a doubling, from a quarter to a thousand */
    saturation = makeDial(
        0, 120,
        [](double v) {
            return v < 0.25 ? 0 : 20 + (int)std::lround(10 * std::log2(v));
        },
        [](int at) {
            return at == 0 ? 0.0 : std::min(1000.0, std::exp2((at - 20) / 10.0));
        },
        2, 0.25);
    dialRow(TR("Dialog", "Saturation:"), saturation);
    remember = new QCheckBox(TR("Layers", "Black, white and gray remember "
                                          "the tint"),
                             light);
    remember->setToolTip(
        TR("Layers", "Those of the palette keep, too faint to be seen, the "
                     "tint of the colors beside them: the exposure brings it "
                     "back from black and from white, the saturation from "
                     "gray."));
    lit->addRow(remember);
    all->addWidget(light);

    connect(light, &QGroupBox::clicked, this, &LayerPanel::lightChanged);
    connect(remember, &QCheckBox::clicked, this, &LayerPanel::lightChanged);
    connect(target, &QComboBox::activated, this,
            [this](int) { shiftChanged(); });
    connect(multiplier, &QDoubleSpinBox::valueChanged, this,
            [this](double) { shiftChanged(); });
    connect(addShared, &QPushButton::clicked, this, [this] { add(0); });
    connect(addOwn, &QPushButton::clicked, this, [this] { add(1); });
    connect(remove, &QPushButton::clicked, this,
            [this] { command("layerdelete", {current()}); });
    connect(up, &QToolButton::clicked, this,
            [this] { command("layermove", {current(), current() + 1}); });
    connect(down, &QToolButton::clicked, this,
            [this] { command("layermove", {current(), current() - 1}); });
    connect(list, &QListWidget::currentRowChanged, this, [this](int row) {
        if (!filling && row >= 0 && layerOf(row) != current())
            command("layerselect", {layerOf(row)});
    });
    connect(list, &QListWidget::itemChanged, this, &LayerPanel::itemChanged);
    /* While the slider is held the number follows it; the picture waits for
     * it to be let go. */
    connect(opacity, &QSlider::valueChanged, this, [this](int value) {
        if (filling)
            return;
        const QSignalBlocker quiet(percent);
        percent->setValue(value);
        if (!opacity->isSliderDown())
            settingsChanged();
    });
    connect(opacity, &QSlider::sliderReleased, this,
            &LayerPanel::settingsChanged);
    connect(percent, &QSpinBox::valueChanged, this, [this](int value) {
        if (filling)
            return;
        const QSignalBlocker quiet(opacity);
        opacity->setValue(value);
        settingsChanged();
    });
    connect(blend, &QComboBox::activated, this,
            [this](int) { settingsChanged(); });
    connect(own, &QCheckBox::clicked, this,
            [this](bool on) { command("layerown", {current(), on}); });
    connect(alpha, &QPushButton::clicked, this,
            [this] { open("alphapalette"); });
    connect(background, &QPushButton::clicked, this,
            &LayerPanel::chooseBackground);
    connect(transparent, &QCheckBox::clicked, this,
            [this](bool on) { command("layertransparent", {on}); });

    fill();
}

int LayerPanel::layerOf(int row) const { return list->count() - row; }
int LayerPanel::rowOf(int layer) const { return list->count() - layer; }
int LayerPanel::current() const { return uih->layers->active + 1; }

void LayerPanel::changed()
{
    if (waiting)
        return;
    waiting = true;
    QTimer::singleShot(0, this, [this] {
        waiting = false;
        fill();
    });
}

void LayerPanel::fill()
{
    const struct fractal_layers *l = uih->layers;
    const struct fractal_layer *f = &l->layer[l->active];
    filling = true;
    list->clear();
    for (int i = l->count - 1; i >= 0; i--) {
        QListWidgetItem *item = new QListWidgetItem(nameOf(l, i), list);
        item->setFlags(Qt::ItemIsEnabled | Qt::ItemIsSelectable |
                       Qt::ItemIsUserCheckable | Qt::ItemIsEditable);
        item->setCheckState(l->layer[i].visible ? Qt::Checked : Qt::Unchecked);
        /* what sets apart the layers that cost a calculation */
        QFont font = item->font();
        font.setItalic(l->layer[i].own && l->count > 1);
        item->setFont(font);
    }
    list->setCurrentRow(rowOf(l->active + 1));
    if (!opacity->isSliderDown()) {
        opacity->setValue(f->opacity);
        percent->setValue(f->opacity);
    }
    blend->setCurrentIndex(f->blend);
    target->clear();
    target->addItem(TR("Layers", "The one below"), 0);
    for (int i = l->count - 1; i >= 0; i--)
        if (i != l->active)
            target->addItem(nameOf(l, i), i + 1);
    target->setCurrentIndex(std::max(0, target->findData(f->target)));
    multiplier->setValue((double)f->multiplier);
    form->setRowVisible(target, blend_shifts(f->blend));
    form->setRowVisible(multiplier, blend_shifts(f->blend));
    light->setChecked(l->light.on);
    exposure.show((double)l->light.exposure);
    contrast.show((double)l->light.contrast);
    saturation.show((double)l->light.saturation);
    remember->setChecked(l->light.remember);
    own->setChecked(f->own && l->count > 1);
    own->setEnabled(l->count > 1);
    remove->setEnabled(l->count > 1);
    up->setEnabled(l->active < l->count - 1);
    down->setEnabled(l->active > 0);
    transparent->setChecked(l->transparent);
    background->setEnabled(!l->transparent);
    QPixmap swatch(16, 16);
    swatch.fill(QColor(l->background[0], l->background[1], l->background[2]));
    background->setIcon(QIcon(swatch));
    filling = false;
}

/* A command whose parameters are all numbers. */
void LayerPanel::command(const char *name, std::initializer_list<int> numbers)
{
    /* an animation being replayed has the picture to itself */
    if (uih->play) {
        changed();
        return;
    }
    dialogparam *p =
        (dialogparam *)calloc(numbers.size(), sizeof(dialogparam));
    int i = 0;
    for (int n : numbers)
        p[i++].dint = n;
    run(menu_findcommand(name), p);
    changed();
}

void LayerPanel::add(int kind)
{
    if (uih->play)
        return;
    dialogparam *p = (dialogparam *)calloc(2, sizeof(dialogparam));
    p[0].dstring = strdup("");
    p[1].dint = kind;
    run(menu_findcommand("layeradd"), p);
}

void LayerPanel::set(int layer, const QString &name, bool visible, int opacity,
                     int blend)
{
    if (uih->play) {
        changed();
        return;
    }
    dialogparam *p = (dialogparam *)calloc(5, sizeof(dialogparam));
    p[0].dint = layer;
    p[1].dstring = strdup(name.toUtf8().constData());
    p[2].dint = visible;
    p[3].dint = opacity;
    p[4].dint = blend;
    run(menu_findcommand("layerset"), p);
    changed();
}

void LayerPanel::itemChanged(QListWidgetItem *item)
{
    if (filling)
        return;
    const int layer = layerOf(list->row(item));
    if (layer < 1 || layer > uih->layers->count)
        return;
    const struct fractal_layer *f = &uih->layers->layer[layer - 1];
    /* the number it goes by for want of a name is not one */
    QString name = item->text().trimmed();
    if (!f->name[0] && name == nameOf(uih->layers, layer - 1))
        name.clear();
    set(layer, name, item->checkState() == Qt::Checked, f->opacity, f->blend);
}

void LayerPanel::settingsChanged()
{
    const struct fractal_layer *f = &uih->layers->layer[uih->layers->active];
    if (filling ||
        (f->opacity == percent->value() && f->blend == blend->currentIndex()))
        return;
    set(current(), QString::fromUtf8(f->name), f->visible, percent->value(),
        blend->currentIndex());
}

void LayerPanel::shiftChanged()
{
    const struct fractal_layer *f = &uih->layers->layer[uih->layers->active];
    const int to = target->currentData().toInt();
    if (filling)
        return;
    /* the number shown is a rounded one */
    if (f->target == to &&
        std::fabs((double)f->multiplier - multiplier->value()) < 0.0005)
        return;
    if (uih->play) {
        changed();
        return;
    }
    dialogparam *p = (dialogparam *)calloc(3, sizeof(dialogparam));
    p[0].dint = current();
    p[1].dint = to;
    p[2].number = multiplier->value();
    run(menu_findcommand("layershift"), p);
    changed();
}

void LayerPanel::lightChanged()
{
    const struct layer_light *now = &uih->layers->light;
    if (filling)
        return;
    const auto either = [](number_t is, const Dial &d) -> number_t {
        const double half = std::pow(0.1, d.number->decimals()) / 2;
        return std::fabs((double)is - d.number->value()) <= half * 1.001
                   ? is
                   : (number_t)d.number->value();
    };
    const number_t e = either(now->exposure, exposure),
                   c = either(now->contrast, contrast),
                   s = either(now->saturation, saturation);
    if (now->on == light->isChecked() && now->remember == remember->isChecked() &&
        now->exposure == e && now->contrast == c && now->saturation == s)
        return;
    if (uih->play) {
        changed();
        return;
    }
    dialogparam *p = (dialogparam *)calloc(5, sizeof(dialogparam));
    p[0].dint = light->isChecked();
    p[1].number = e;
    p[2].number = c;
    p[3].number = s;
    p[4].dint = remember->isChecked();
    run(menu_findcommand("layerlight"), p);
    changed();
}

void LayerPanel::chooseBackground()
{
    const unsigned char *now = uih->layers->background;
    QColorDialog *dialog =
        new QColorDialog(QColor(now[0], now[1], now[2]), this);
    dialog->setAttribute(Qt::WA_DeleteOnClose);
    connect(dialog, &QColorDialog::colorSelected, this,
            [this](const QColor &color) {
                command("layerbackground",
                        {color.red(), color.green(), color.blue()});
            });
    dialog->open();
}
