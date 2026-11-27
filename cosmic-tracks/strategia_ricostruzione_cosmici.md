# Ricostruzione dei raggi cosmici e misura della risoluzione temporale

## 1. Obiettivo e strategia generale

L'obiettivo dell'analisi è utilizzare i segnali prodotti dai raggi cosmici nel calorimetro per ricostruire una traiettoria nel piano XY e stimare la risoluzione temporale dei singoli cristalli in funzione dell'ampiezza del segnale. La traiettoria permette di stimare la distanza percorsa dal raggio cosmico e quindi il tempo di volo tra cristalli.
Si assume una traiettoria rettilinea nel piano XY. Per la misura temporale si assume inoltre un cosmico diretto dall'alto verso il basso e con velocità pari a quella della luce nel vuoto.

``` text
run125472_caloreco.root + calibrazione T0 + mappa dei vicini
                     |
              cosmic_clusters.C
        Selezione hit e costruzione cluster
                     |
              clusters_125472.root
                     |
                cluster_fit.C <--- cluster_geometry.hxx
          Baricentri per riga e fit ortogonale
                     |
              cluster_fit_125472.root
                     |
              cluster_time_resolution.C <--- template_times_125472.root
        Refit, intersezioni, TOF e residui temporali
                     |
             Risoluzione temporale vs ADC
```

La documentazione descrive il comportamento delle macro fornite. 

## 2. `cosmic_clusters(1).C` --- Selezione del segnale e costruzione dei cluster

### Scopo

Trasformare i singoli impulsi registrati dai SiPM in hit associati ai cristalli e raggruppare gli hit compatibili con il passaggio di una stessa particella. Un cluster è un candidato a traccia cosmica, non ancora una traiettoria verificata mediante fit.

### 2.1 Selezione degli eventi

La macro legge il TTree `sidet` e applica una preselezione:

-   Considera solo le entry dispari, secondo la numerazione originale a partire da zero.
-   Richiede da 8 a 100 hit di input, estremi inclusi. Questo serve e escludere eventi di laser.
-   Esclude gli eventi con informazioni incomplete o dimensioni degli array incoerenti.



### 2.2 Costruzione di un hit di cristallo (`makeHits`)

Ogni cristallo viene letto da due lati, identificati come 0 e 1 (left e right). La macro raggruppa gli impulsi validi per identificativo del cristallo e lato, considerando solo quelli di tipo 0.

Per accettare un cristallo richiede:

-   Esattamente un impulso per ciascun lato. Il conteggio avviene prima dei tagli sulle waveform: eventuali duplicati rendono ambiguo il cristallo anche se uno degli impulsi sarebbe successivamente scartato.
-   Due canali DAQ validi e distinti, con coordinate finite e coincidenti.
-   Entrambe le waveform devono superare il controllo `passesWaveform`, ereditato da `cosmic_tracks.C`, che include il controllo di saturazione secondo il commento della macro.

La soglia minima di ampiezza non viene applicata separatamente ai due lati, ma alla loro media:

$$A_{cry}=\frac{A_L+A_R}{2}$$

Il valore di default richiede strettamente $A_{cry}>200$ ADC.

Per ciascun lato il tempo viene corretto mediante l'offset di calibrazione T0 del canale:

$$t_L=Tval_L+templTime_L-T0_L$$

$$t_R=Tval_R+templTime_R-T0_R$$

$$t_{cry}=\frac{t_L+t_R}{2}$$

La media fornisce una misura temporale unica per cristallo; la sottrazione degli offset mira a rendere confrontabili canali diversi. Si richiede che il tempo medio sia finito. La macro conserva anche gli indici originali dei due impulsi, necessari per recuperare successivamente i tempi ottenuti dal template fit.

### 2.3 Mappa delle adiacenze (`crystal_neighbors.txt`)

Il file contiene 1348 righe, con identificativi da 0 a 1347. Il primo numero di ogni riga identifica un cristallo; quelli successivi identificano i suoi vicini. Ad esempio, il cristallo 0 ha come vicini 1, 15, 16, 17 e 59.

La geometria viene rappresentata come un grafo: i nodi sono i cristalli e gli archi sono le relazioni di vicinanza. La macro verifica che la mappa sia completa, senza duplicati o auto-connessioni, reciproca, con al massimo sei vicini per cristallo e senza collegamenti tra dischi differenti. In questo modo non è necessario calcolare una distanza geometrica per ogni coppia durante il clustering, ma controllare solo gli elementi di una lista.

### 2.4 Algoritmo di clustering (`findClusters`)

L'algoritmo è una crescita del cluster mediante una selezione geometrica, inserendo un vincolo temporale globale.

1.  Si prende un hit non ancora visitato come seme (si va in ordine di numero di cristallo).
2.  Si esaminano i suoi vicini presenti tra gli hit selezionati.
3.  Si aggiunge un vicino se non è già visitato e se la sua inclusione mantiene compatibile l'intervallo temporale dell'intero cluster.
4.  Si ripete il procedimento esplorando anche i vicini dei cristalli appena aggiunti, fino a esaurire le possibilità di crescita.

Il vincolo temporale è:

$$\max_{i\in C}(t_i)-\min_{i\in C}(t_i)\leq 30\ \mathrm{ns}$$

Il valore di 30 ns è il default configurabile. Non basta che due vicini abbiano tempi simili: tutti i cristalli del cluster devono rientrare nella stessa finestra complessiva. Questo evita che tracce cosmiche vicine ma temporalmente distanti rientrino nello stesso cluster.

Esempio: con tempi 0, 3, 5 e 40 ns, il quarto hit non può essere aggiunto a un cluster che contiene già i primi tre.

La crescita è greedy: i semi e i vicini vengono visitati in ordine di identificativo, non di ampiezza.

### 2.5 Selezione finale e output

Un cluster viene conservato se contiene almeno quattro cristalli distribuiti su almeno quattro coordinate Y distinte (righe). Il requisito garantisce un'estensione verticale minima e rende possibile il successivo refit con una riga esclusa, nonché rendere più plausibile l'ipotesi di moto solo sul piano XY.

Il file `clusters_125472.root` contiene il TTree `clusters`, con una entry per cluster accettato: identificativi dell'evento, numero di cristalli e righe, coordinate, ADC, tempi e indici originali degli impulsi. Possono esistere più cluster nello stesso evento.

## 3. `cluster_fit.C` --- Ricostruzione della traiettoria

### Scopo

Associare a ciascun cluster una retta nel piano XY. Il fit non utilizza direttamente tutti i centri dei cristalli come punti indipendenti: costruisce prima un punto rappresentativo per ogni riga.

### 3.1 Baricentro pesato per riga

I cristalli con la stessa coordinata Y vengono raggruppati. La coordinata X rappresentativa è la media pesata con le ampiezze ADC:

$$x_{row}=\frac{\sum_i A_i x_i}{\sum_i A_i},\qquad y_{row}=y_i$$

Se una riga contiene due cristalli con X pari a 0 e 34 mm e ampiezze pari a 300 e 600 ADC, il punto rappresentativo si trova a circa 22,7 mm. Un cristallo con segnale maggiore influenza maggiormente la posizione stimata. Dato che per le MIP dE/dx è costante, l'energia depositata è circa proporzionale alla lunghezza attraversata. Dunque, se in un cristallo osservo un picco superiore è ragionevole pensare che il cosmico sia passato maggiormente da tale cristallo  (con una certa incertezza dovuta al campionamento discreto della DIRAC). Un futuro miglioramento del codice potrebbe prevedere l'utilizzo dell'energia invece del picco registrato.

Il risultato è un insieme di punti ordinati per Y crescente. Ogni riga contribuisce una sola volta al fit, indipendentemente dal numero di cristalli o dall'ADC totale.

### 3.2 Fit ortogonale

La retta viene descritta da un punto $(x_0,y_0)$ e da un angolo $\phi$ rispetto all'asse X:

$$\vec r(s)=(x_0,y_0)+s(\cos\phi,\sin\phi)$$

Si minimizzano le distanze perpendicolari dei punti dalla retta, anziché i soli residui verticali di un fit lineare ordinario. Questo è utile perché entrambe le coordinate hanno una incertezza e la traiettoria può essere quasi verticale, portando a una divergenza della sua derivata.

### 3.3 Qualità del fit

La macro assume una stessa incertezza isotropa per tutti i punti, ottenuta dalla deviazione standard di una distribuzione uniforme su una larghezza di 34 mm, anche quando il punto x è stato ricorstruito con la media pesata:

$$\sigma_{XY}=\frac{34}{\sqrt{12}}\ \mathrm{mm}\simeq9.81\ \mathrm{mm}$$

Il residuo spaziale con segno è la proiezione dello scarto sulla normale alla retta:

$$d_i=-\sin\phi(x_i-x_0)+\cos\phi(y_i-y_0)$$

$$\chi^2=\sum_i\frac{d_i^2}{\sigma_{XY}^2},\qquad ndf=N_{rows}-2$$

Il rapporto $\chi^2/ndf$ può essere usato come indicatore di linearità, ma nelle macro fornite non è applicato alcun taglio su questo valore.
### Output

`cluster_fit_125472.root`, TTree `fits`: una entry per cluster, con parametri della retta, punti per riga, residui spaziali, chi-quadro e gradi di libertà. Viene salvata anche l'incertezza geometrica utilizzata.

## 4. `cluster_geometry.hxx` --- Algoritmo matematico condiviso

### Scopo

Fornire la stessa procedura di fit sia per la ricostruzione iniziale sia per i refit della risoluzione temporale. È un header di supporto.

### Logica: minimizzazione della distanza ortogonale 

1.  Si calcola il baricentro della retta. Si dimostra che se gli errori sono tutti uguali allora la retta di best fit passa per:
       $x_0 = \frac{1}{N} \sum_{i=1}^{N} x_i $,      $ y_0 = \frac{1}{N} \sum_{i=1}^{N} y_i$.
2.  Si calcolano le coordinate dei punti rispetto a tale centro, $\Delta x_i = x_i - x_0$, $\Delta y_i$.
3.  Si calcolano le somme dei quadrati degli scarti in X e Y e dei loro prodotti incrociati.
4.  Si trova l'angolo $\phi$ che minimizza la distanza otogonale. Il problema può essere risolto analiticamente.

Indicando queste somme con $S_{xx},S_{yy},S_{xy}$, l'angolo si ottiene direttamente:

$$\phi=\frac12\operatorname{atan2}(2S_{xy},S_{xx}-S_{yy})$$

L'angolo viene riportato nell'intervallo $[0,\pi)$, dato che il problema è invariante per rotazioni di 180 gradi.

## 5. `cluster_time_resolution.C` --- Risoluzione temporale

### Scopo

Misurare la dispersione delle differenze temporali tra cristalli attraversati dal cosmico, dopo aver sottratto il tempo di volo previsto dalla geometria.

### 5.1 Recupero dei tempi

La macro usa tre file ROOT: cluster, fit e tempi esportati dal template fit (`template_times_125472.root`, TTree `pulses`). Verifica che provengano dalla stessa sorgente `sidet` tramite UUID e che cluster e fit siano allineati per entry e indice di cluster.

I tempi finali non sono semplicemente quelli salvati nel cluster: vengono recuperati usando l'entry originale e l'indice di ciascun impulso. Per ogni lato si sottrae il T0 dal tempo esportato `tRaw`; si calcolano poi tempo e ampiezza medi dei due lati. Si controlla la corrispondenza di cristallo e lato. Se manca uno dei due impulsi, la coppia non viene utilizzata.

### 5.2 Refit escludendo una riga alla volta

Per ogni coppia di righe consecutive nell'elenco delle righe occupate, si esclude dal fit il punto rappresentativo corrispondente alla riga inferiore e si rifitta la retta con tutti gli altri punti. La riga superiore rimane nel fit. Con quattro righe restano almeno tre punti. Dunque se ho N righe, il fit viene ripetuto N-1 volte.

Questo riduce l'influenza della posizione della riga inferiore sulla traiettoria utilizzata per prevederne l'attraversamento. Non è una rimozione di entrambe le righe e non rende indipendenti tutte le coppie dello stesso cluster.

### 5.3 Intersezione con i cristalli

La retta viene orientata verso il basso. Per ciascuna delle due righe si cercano i cristalli del cluster intersecati dalla retta e si sceglie quello con il primo punto di ingresso lungo il verso di percorrenza. 

La larghezza utilizzata è ricavata dall'incertezza salvata dal fit: $w=\sqrt{12}\sigma_{XY}=34$ mm. La funzione `crystalCrossing` restituisce le coordinate longitudinali di ingresso e uscita. Il dettaglio dell'algoritmo di intersezione non è disponibile nei file forniti.

Si scartano le rette praticamente orizzontali, le coppie senza intersezioni valide e quelle con ordine di ingresso incoerente.

### 5.4 Tempo di volo (TOF) e residuo temporale

La distanza è misurata lungo la retta tra i due punti di ingresso, non tra i centri dei cristalli:

$$D=s_{lower}-s_{upper}$$

$$TOF=\frac{D}{c}$$

$$\Delta t=t_{lower}-t_{upper}-TOF$$

Per esempio, con una distanza di 34 mm il TOF è circa 0,113 ns. Se la differenza misurata è 0,30 ns, il residuo è circa 0,187 ns.

In condizioni ideali il residuo dovrebbe essere centrato attorno a zero. La dispersione contiene le fluttuazioni temporali dei due cristalli, ma può includere anche errori geometrici e di calibrazione. La correzione usa la distanza proiettata in XY: eventuali componenti longitudinali della traiettoria non sono ricostruite da queste macro.

### 5.5 Suddivisione in intervalli di ampiezza

La macro suddivide l'intervallo da 200 ADC (default configurabile) a 2000 ADC in bin logaritmici, cioè con rapporto costante tra bordi consecutivi. Questo permette di studiare la dipendenza della risoluzione dall'ampiezza.

Una coppia contribuisce alla misura solo se entrambe le ampiezze medie dei cristalli appartengono allo stesso bin valido. L'ADC rappresentativo del bin è la media delle ampiezze delle coppie effettivamente utilizzate, non il centro geometrico del bin. I residui delle coppie valide geometricamente e temporalmente vengono salvati anche quando non appartengono allo stesso bin (indice -1).

### 5.6 Fit gaussiano dei residui

Per ciascun bin si analizza la distribuzione dei residui temporali mediante la funzione condivisa `fitCore`. L'intento dichiarato è fittare il nucleo gaussiano della distribuzione, ricavando media, sigma e incertezza sulla sigma. Il nucleo rappresenta la parte centrale della distribuzione, distinta da eventuali code.


### 5.7 Dalla risoluzione della coppia a quella del cristallo

Se i due cristalli hanno risoluzioni uguali e fluttuazioni indipendenti, e se l'incertezza sul TOF è trascurabile:

$$\sigma_{\Delta t}^2=\sigma_{upper}^2+\sigma_{lower}^2=2\sigma_{cry}^2$$

$$\boxed{\sigma_{cry}=\frac{\sigma_{\Delta t}}{\sqrt{2}}}$$

Anche l'incertezza statistica sulla sigma viene divisa per $\sqrt{2}$. Per esempio, una larghezza dei residui di 0,42 ns corrisponde a una risoluzione stimata di circa 0,30 ns per cristallo.


### Output

-   `cluster_resolution_125472.root`: TTree `residuals` con coppie, ampiezze, tempi, distanza, TOF e residuo; grafico `crystal_resolution` con risoluzione in ns in funzione dell'ADC medio e incertezze verticali.
-   `cluster_resolution_125472.csv`: estremi dei bin, ADC medio, numero di coppie, media e sigma del nucleo, incertezze e risoluzione per cristallo.

## 6. Riepilogo dei criteri e delle ipotesi

  ------------------------------------------------------------------------------------------------------------------------------
  Fase                                Criterio o ipotesi
  ----------------------------------- ------------------------------------------------------------------------------------------
  Eventi                              Entry dispari, non laser, 8--100 hit

  Cristallo                           Un impulso per lato, waveform valide, ADC medio \> 200 di default

  Cluster                             Adiacenza, intervallo temporale globale ≤ 30 ns di default, almeno 4 righe e 4 cristalli

  Fit                                 Baricentro ADC per riga, fit ortogonale non pesato tra righe

  Geometria                           Larghezza 34 mm, traiettoria rettilinea XY

  TOF                                 Verso discendente, velocità c, distanza tra ingressi

  Risoluzione                         Coppie nello stesso bin ADC, fit del nucleo, divisione per radice di 2
  ------------------------------------------------------------------------------------------------------------------------------


## 7. Conclusione

La strategia collega la ricostruzione spaziale alla misura temporale: la selezione identifica cristalli affidabili, il clustering isola gruppi compatibili, il fit stima la direzione del cosmico e il refit permette di prevedere gli ingressi nelle righe. La sottrazione del TOF rende le differenze temporali più direttamente interpretabili in termini di risoluzione del rivelatore. La misura finale è una stima della risoluzione temporale per cristallo in funzione dell'ampiezza, subordinata alle ipotesi geometriche e statistiche descritte.
