# Livelli, trasparenza e orbit trap: studio di fattibilità

Appunti del 25 dicembre 2026, sul codice della versione 2.17 (commit 5bf62c3,
ramo `claude/antialiasing-adattivo`), scritti prima di cominciare. I numeri di
riga valgono per quel commit. Tutti e cinque i punti sono poi stati
implementati sul ramo `claude/livelli-orbit-trap`: che cosa è stato deciso, e
dove si è fatto diversamente da qui, è nel paragrafo che segue.

## Come è stato fatto

- **Un ciclo in più per formula**, generato da `docalc.h`, che restituisce
  l'orbita (`struct orbit` in `src/include/layers.h`) invece di un colore.
  Passa di lì solo un'immagine con più livelli, una trappola o una palette di
  trasparenza; tutte le altre usano i cicli di prima, al bit.
- **Livelli indipendenti calcolati pixel per pixel**, e non uno dopo l'altro
  in immagini separate come proposto al punto 2: il motore di zoom resta uno
  solo, e antialiasing e antialiasing adattivo funzionano senza modifiche.
  Il parser delle formule utente è uno per thread e per livello.
- **Una sola vista** per tutti i livelli: finché uno è indipendente, scegliere
  una formula non cambia la vista.
- **La trappola vede anche il punto di partenza**, quando è il pixel stesso;
  saltarne uno dà ciò che fa `trap()` nelle formule utente.
- **L'immagine della trappola** è per default una copia in `xaos-images/`
  accanto alla posizione, con percorso relativo; a scelta (menu File) è in
  base64 nel file. Un percorso fuori dalla cartella della posizione è
  rifiutato. Niente mipmap: contro la grana c'è l'antialiasing.
- **I livelli stanno in un pannello flottante** (`src/ui/layerpanel.cpp`),
  aperto e chiuso dal menu Vista. Ogni sua azione è un comando come quelli
  delle posizioni, quindi entra nell'annullamento e nelle registrazioni.
- **Limite rimasto**: cambiare opacità o palette di un livello ricalcola
  l'immagine, come previsto al punto 1.

## Colori come luce, fusioni e shift (26 dicembre 2026)

- **Le fusioni tagliavano al nero e al bianco**, e il colore era perso. Con
  «Colori come luce» un colore resta in virgola mobile dalla palette allo
  schermo, su una curva da pellicola: uguale fino a 0,7, poi sempre più vicina
  al bianco senza arrivarci. Solo la somma cambia aritmetica; esposizione,
  contrasto e saturazione si applicano una volta, alla fine.
- **HSL scartato**: non recupera ciò che è già stato tagliato e aggiunge
  rumore di tinta vicino al grigio.
- **La tinta ricordata** è scritta nella tabella della palette sotto il mezzo
  gradino di uno schermo a 8 bit, quindi da spenta non si vede.
- **Lo shift si misura in voci e non in giri di palette**: una palette ha
  decine di migliaia di voci, e un quarto di giro era già rumore. Un
  moltiplicatore di 1 sono 64 voci, come un'unità di distanza delle trappole.
- **Il bersaglio dello shift** è un numero di livello, rinumerato quando i
  livelli si aggiungono, si cancellano o si spostano.

## Il punto che decide tutto

Calcolo e colore sono fusi. Ogni ciclo di `src/engine/docalc.h` finisce con
`OUTPUT()` (`src/engine/formulas.cpp:372`), che restituisce un pixel già
colorato. Il motore di zoom (`zoom.cpp`, `zoomd.h`) conserva e ricicla solo
quei pixel: z, iterazioni e orbita vanno persi. `cfractalc`, `cpalette`,
`cformula`, `cimage` e `cursymmetry` sono globali uniche, riempite da
`set_fractalc` (`src/engine/fractal.cpp`): un solo frattale alla volta.

| Funzione | Difficoltà | Dipende da |
| --- | --- | --- |
| Orbit trap vero | media | niente |
| Livelli con calcolo condiviso | media | niente |
| Palette di trasparenza | medio-bassa | livelli, o uno sfondo |
| Image orbit trap | medio-alta | orbit trap |
| Livelli indipendenti | alta | livelli condivisi |

Ordine consigliato: **orbit trap → livelli condivisi → palette di trasparenza
→ image orbit trap → livelli indipendenti**.

## 1. Livelli che condividono il calcolo principale

Come:

- il ciclo restituisce un risultato grezzo: z, c, iterazioni, conteggio
  smooth, dentro o fuori;
- il risultato si colora N volte, una per livello, e gli N colori si fondono
  dentro `calculate()` (`src/engine/calculate.h`), che continua a restituire
  un solo pixel;
- zoom, antialiasing e antialiasing adattivo restano quasi intatti.
  L'iterazione si paga una volta, la colorazione N volte.

Difficoltà:

- `color_output`, `incolor_output` e le altre funzioni di colore leggono le
  globali: devono ricevere le impostazioni del livello;
- `SMOOTHOUTPUT` (`formulas.cpp:496`) porta z oltre il bailout e poi la
  sovrascrive (`PRESMOOTH`): per mischiare livelli smooth e non smooth va
  salvata prima la z di fuga, parte reale e immaginaria;
- simmetrie, periodicità e boundary tracing (`BTRACEOK`) valgono solo se
  vanno bene a tutti i livelli.

Limite: cambiare opacità o palette di un livello ricalcola l'immagine. Per
evitarlo servirebbe un buffer dei dati grezzi portato in giro dal motore di
zoom, molto più invasivo.

## 2. Livelli che non condividono il calcolo

Come:

- un contesto, un'immagine e un motore di zoom per livello, calcolati uno
  dopo l'altro e poi fusi da un filtro;
- `set_fractalc` ricarica già le globali a ogni fotogramma e il motore di zoom
  ha già uno stato per istanza (`getzcontext`); `subwindow.cpp` è un
  precedente parziale.

Difficoltà:

- il parser delle formule utente è uno per thread (`sffe_formula_local`,
  `formulas.cpp:3017`): ne serve uno per livello;
- l'antialiasing adattivo (`adaptive.cpp`) richiama `calculate()` su un solo
  frattale, e `adaptive_frame` in `render.cpp` accetta solo motore di zoom e
  antialiasing in fila: vanno estesi;
- salvataggio, undo e interfaccia presumono un solo `fcontext`.

Costo: tempo e memoria crescono circa con il numero di livelli, e lo zoom in
tempo reale ne risente.

## 3. Secondo livello di palette, di trasparenza

Come: una seconda sfumatura di sola opacità, letta dallo stesso indice del
colore, con spostamento e velocità propri.

Difficoltà:

- la lettura della palette è ripetuta in `color_output`, `incolor_output`,
  `SMOOTHOUTPUT` e `color_at_place`, più `truecolor_output` che la salta: va
  prima unificata;
- il byte alfa è forzato a 255 (`info.truec.alpha` in `palette.cpp`,
  `interpoltype` in `filter.h`);
- per esportare PNG trasparenti bisogna passare da `QImage::Format_RGB32` ad
  `ARGB32` (`src/ui/image_qt.cpp`), con antialiasing ad alfa premoltiplicato.

Con un livello solo mostra soltanto lo sfondo.

## 4. Orbit trap vero

Oggi `trap()` (`src/sffe/sffe_cmplx_gsl.cpp`, `sftrap`) vale solo nelle
formule utente e solo all'interno: consegna la distanza minima all'ultima
iterazione consentita, a cui i punti che fuggono non arrivano.

Come:

- una terza variante dei cicli, accanto a normale e smooth, che a ogni passo
  aggiorna distanza minima, iterazione e punto della trappola;
- `docalc.h` si include già da solo per la variante smooth: le 31 formule
  erediterebbero anche questa, a costo zero quando è spenta;
- impostazioni possibili: forma, centro, dimensione, rotazione, soglia,
  minimo/primo/ultimo passaggio, iterazioni iniziali da saltare.

Difficoltà:

- il ciclo `UNCOMPRESS` srotola 8 iterazioni e poi torna indietro, e
  sporcherebbe il minimo: meglio un ciclo semplice per questa variante;
- i passi in più di `SMOOTHBEYOND` non vanno contati;
- periodicità e boundary tracing vanno spenti;
- i nuovi modi di colorazione vanno in coda, per non cambiare i numeri nelle
  posizioni salvate.

## 5. Image orbit trap vero

Come:

- la trappola è un rettangolo con posizione, scala e rotazione;
- quando l'orbita ci cade dentro si legge il pixel dell'immagine: se è opaco
  si prende, se è trasparente si prosegue;
- il colore salta la palette, come fa `truecolor_output`.

Difficoltà:

- l'immagine appare rimpicciolita moltissime volte: servono mipmap o
  l'antialiasing adattivo;
- il caricamento va fatto dal lato Qt, passando al motore un buffer semplice,
  perché i test del motore si compilano senza Qt.

Da decidere (deciso: tutti e due, vedi sopra): la posizione salvata dipende da un file esterno. Percorso
relativo (leggero ma fragile) o immagine incorporata (robusta ma pesante).

## In più, per ogni voce

Dialoghi e menu, salvataggio e undo, test nelle due precisioni, una posizione
in `tests/positions/`, le sei traduzioni e la guida nelle sette lingue, come
dice `CLAUDE.md`. Per i livelli l'interfaccia può pesare quanto il motore.
