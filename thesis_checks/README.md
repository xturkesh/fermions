# Tesi di M. A. Rampp (TU Dresden / MPI-PKS, 2026) — problemi aperti e margini di miglioramento

*"Exact Solutions of Quantum Many-Body Dynamics with Unitary Circuits"*, 211 pagine,
basata su RMC23, RC24, RRC24, RRC25a, RRC25b, RRC26.

Questo file raccoglie (1) i punti in cui **abbiamo già fatto meglio della tesi**, con
verifica numerica riproducibile in questa cartella, (2) il **catalogo completo dei problemi
aperti**, dichiarati o impliciti, capitolo per capitolo, e (3) una **classifica** di dove
conviene investire.

> **Aggiornamento del 22 dicembre 2026: i risultati nuovi.** Dettagli, dimostrazioni e
> figure nelle note (§3.7, §5.3–5.6).
>
> 1. **OTOC, oltre la proiezione (§3.7 delle note).** La teoria proiettata su MCS è solo
>    l'ordine più basso, ma la *struttura* a random walk è esatta. Sotto l'ipotesi che
>    l'autovalore subleading `z_2` della light-cone transfer matrix abbia un solo blocco di
>    Jordan (congettura di Huang–Li–Huse–Chan, arXiv:2308.16179), per `n` fissato
>    `C(n,m) = 1 + [u^{n−1}] B̂(u) a(u)^m + O(|λ_3|^m)`, con `a(u) = z_2 + c^{⟨−1⟩}(u/q)` e
>    `c` letta dalla catena di Jordan. Verificata a 12–15 cifre fino a `n = 5` per gate
>    perturbati e per gate Haar lontani dal punto dual-unitario (qubit), e per due gate su
>    qutrit (`otoc_jordan.py`). Sul fronte l'errore è 10⁻⁶–10⁻¹² contro il 6–17% della teoria
>    proiettata. Ne segue una stima di `v_B` oltre la proiezione: 0.95619(1) contro 0.95596
>    proiettato a ε = 0.4, 0.9159(8) contro 0.91379 a ε = 0.6 (`otoc_jordan_vb.py`). L'ipotesi
>    del blocco unico è una condizione di genericità: segue dalla molteplicità minima più la
>    non diagonalizzabilità a `n = 2`. Limiti: `a(1) = 1` è solo verificato numericamente;
>    lontano dal punto DU alcuni "pesi" dei passi sono negativi; `n ≤ 5`.
> 2. **Due teoremi di riducibilità (§5.3, §5.4).** (a) *Pseudo-rette*: se due worldline
>    qualsiasi del circuito di SWAP si incontrano al più una volta, ogni diagramma è
>    riducibile, per regioni di forma qualsiasi e per ogni posizione delle due giunzioni; in
>    questa forma vale anche il viceversa. (b) *Due classi*: per fili monotoni nel tempo, se
>    quelli che partono da archi inferiori diversi si incontrano al più una volta, il
>    diagramma è riducibile comunque si incontrino gli altri. La dimostrazione di (b) usa due
>    lemmi (un ordine di rimozione senza cicli da ciascun lato; nessun cammino orientato da
>    un filo `b`–`b` a uno `a`–`a`). Verifica: 560 000 + 460 000 circuiti casuali
>    (`pairwise.py`, `twoclass.py`).
> 3. **Classificazione dei reticoli completamente riducibili (§5.5).** Un reticolo ottenuto
>    disponendo a brickwork un base gate è completamente riducibile **se e solo se due
>    worldline che si incontrano più di una volta attraversano sempre gli stessi base gate**.
>    Equivalentemente: in nessun diamante c'è una coppia ostruita, cioè bastano i diagrammi
>    irriducibili a uno e due difetti della tesi, (6.17) e (6.19)(i); quelli a più difetti
>    non decidono mai. È il criterio "in terms of graph theoretic quantities" che la tesi
>    lascia aperto. Verifica: coincide con la riduzione esplicita per tutti i 24 855 base
>    gate del censimento con N = 2, 3, 4 (`classify_lattices.py`), e il censimento rifatto
>    con il solo criterio, senza ridurre alcun diamante, riproduce quello per riduzione
>    esplicita anche per N = 5 (`census_criterion.py`): 87 048 base gate completamente
>    riducibili su 488 432, stessi conteggi per tutte le 62 strutture di raggi. In tutto
>    513 287 base gate, 92 853 completamente riducibili, di cui solo 4092 di pseudo-rette. **Congettura** (riducibilità da un lato solo,
>    come per i gate (C.13) e (C.14) della tesi): i diamanti con `m ≥ n` sono tutti
>    riducibili se e solo se nessuno contiene una coppia ostruita; nessuna eccezione sui
>    49 710 casi del censimento con N ≤ 4 né su 83 000 base gate casuali con N = 5, 6
>    (`onesided.py`), ma qui il teorema delle due classi non basta, e per altri coni di
>    direzioni l'enunciato analogo è falso.
> 4. **Stati iniziali risolubili (§5.6).** Per *ogni* circuito di gate DU a due siti, uno
>    stato di coppie di Bell è risolubile per ogni semiretta al tempo `t` **se e solo se**
>    fino a `t` nessun gate ha un membro di sinistra sull'ingresso sinistro e uno di destra
>    sull'ingresso destro. La sufficienza apre ogni coppia di Bell in un incrocio nel passato
>    e applica il teorema delle due classi; la necessità segue da un lemma di monotonia nel
>    tempo. Nei reticoli periodici di pseudo-rette: esiste `v*` con `v_ℓ ≤ v* ≤ v_r` in ogni
>    coppia, la velocità è `min_v E(v)` (uguale per tutti gli stati risolubili) e stati
>    risolubili esistono sempre. Verifica: 0 discrepanze su 9740 stati periodici e 7485 non
>    periodici in reticoli di pseudo-rette, e su 13 122 stati in reticoli che non lo sono,
>    per ogni taglio e ogni tempo (`quench_theorem.py`); a forza bruta su 16–18 qubit le
>    entropie sono `N_ab ln 2` entro 10⁻¹³ se e solo se vale il criterio, in tutti i 210
>    casi (`quench_brute.py`).
>
> Le dimostrazioni sono state rilette da un revisore indipendente, che le ha anche messe
> alla prova con propri test numerici.
>
> Controllo di sovrapposizione: l'articolo che corrisponde al Cap. 6 (arXiv:2512.15871) non
> contiene 2, 3 e 4; Rampp–Moessner–Claeys (PRL 130, 130402) e Huang et al. non contengono 1
> (i primi hanno il limite di difetti diluiti, i secondi la struttura a blocchi e le
> congetture sul blocco di Jordan). Le ostruzioni a coppie sono i diagrammi irriducibili a 1
> e 2 difetti della tesi (§6.3.1): nostro è il fatto che per i reticoli periodici bastano.

> **Aggiornamento precedente.** Le note complete, con derivazioni, tabelle e figure, sono in
> [`notes/note.pdf`](notes/note.pdf) (sorgente `notes/note.tex`) e sostituiscono questo file
> dove i due differiscono. Rispetto a quanto scritto sotto, le note aggiungono:
>
> * la line tension di Rényi-2 dalla funzione di Cramér del random walk, che riproduce
>   esattamente il risultato Haar; la verifica per qutrit; lo spettro esatto della LCTM;
> * la congettura sul rango DU2 provata anche per q = 4 (ranghi 2, 4, 8 trovati, nessun altro)
>   e gate DU2 con (q, R) = (4, 2) e (4, 8) senza solitoni;
> * l'assenza di gate FDUk propri per k ≥ 4 su qubit;
> * i quench da coppie di Bell nei reticoli completamente riducibili: crescita esatta
>   dell'entanglement pari a min_v E(v), che per i reticoli asimmetrici **non** è E(0)
>   (in §1.2 e §1.3 qui sotto "v_E" indica E(0));
> * Hayden–Preskill nella catena a hopping casuale del repository, con routine Fortran
>   (`src/main_hp.f90`, `makefile.gnu`) e due difetti trovati nel codice esistente;
> * la numerica su anticoncentrazione e magia.

> **Controllo finale del 20 dicembre 2026.** Le note sono state rilette riga per riga contro
> la tesi, i log e arXiv. Quello che è cambiato rispetto al testo qui sotto:
>
> * **§1.2 va ridimensionato.** Il gate su qubit non è nuovo: è il gate «sheared square
>   lattice» di RRC24 (eq. (83)–(84)), con un rappresentante di Clifford in Sommers et al.
>   2024. Inoltre Wuttig, Sous e Sommers, *All Gates in the Two-Qutrit Dual-Unitary
>   Hierarchy*, arXiv:2612.13676 (8 dicembre 2026), classificano in modo rigoroso tutti i
>   gate della gerarchia su qubit e qutrit e dimostrano che per q = 2, 3 ogni gate FDUk
>   soddisfa almeno una condizione DU2: la nostra classificazione numerica coincide con la
>   loro, ma è una conferma, non un risultato nuovo. **Resta nostro**: la verifica che quel
>   gate soddisfa *tutte* le condizioni FDU3 (per q = 2, 3, 4, 5), mentre la tesi (§7.3.2)
>   scrive che ne soddisfa solo due su quattro, e che la ricerca sui Clifford di
>   arXiv:2606.23803, che riporta zero gate FDU3 su qubit, non conta i 2304 gate con una
>   sola condizione DU2, che le soddisfano tutte (`clifford_q2.py` riproduce alla lettera i
>   conteggi pubblicati 10944 / 8640 / 576).
> * **§1.4, q = 3**: la congettura sul rango è dimostrata nello stesso lavoro. La nostra
>   evidenza numerica resta nuova solo per q = 4.
> * La tabella di classificazione su qubit è stata rifatta con invarianti di gauge
>   (`classify_q2.py`): la riga «solo DU3» aveva conteggi dipendenti dalla soglia.
> * Pseudo-rette: 767 casi su 24 855 (non 759 su circa 23 000).
> * Nella tabella dei reticoli i raggi sono ora quelli dell'esempio riportato, non della
>   sua immagine speculare.
> * Per gli altri risultati (OTOC, quench da coppie di Bell, Hayden–Preskill, censimento)
>   la ricerca su arXiv non ha trovato sovrapposizioni.

Avvertenze valide per tutto il documento:

* "nuovo" significa *rispetto alla tesi*. Una ricerca per parole chiave su arXiv non ha
  trovato sovrapposizioni, ma non sostituisce un controllo bibliografico vero
  (in particolare Huang–Li–Huse–Chan 2308.16179 per il §1.1 e Sommers–Huse–Gullans per il §1.2).
* I risultati di *esistenza* (§1.1 formula, §1.2 gate) sono esatti/a precisione macchina.
  I risultati di *non esistenza* o di *classificazione* (§1.2, §1.3, §1.4) sono evidenza
  numerica, non dimostrazioni.

---

## 1. Cosa abbiamo già battuto

### 1.1 Cap. 2 — OTOC vicino al punto dual-unitario: soluzione esatta a tutti gli ordini

**Cosa fa la tesi.** Proietta la light-cone transfer matrix (LCTM) sul "maximally chaotic
subspace" (MCS), ottiene la matrice triangolare (2.22) e valuta il path integral solo
troncando a passi di lunghezza 1 o 2. Per passi più lunghi l'App. A.2.4 si ferma a un
"unknown combinatorial factor" e a un argomento qualitativo. Il confronto numerico (Fig. 2.3,
2.5) è solo fra teoria proiettata e sue troncature: la proiezione su MCS nel limite denso
(Floquet) non viene mai confrontata con la dinamica vera.

**Cosa abbiamo trovato.** La matrice proiettata è di Toeplitz (a parte la prima riga), quindi
il path integral si somma esattamente. Con `z_k = (B_k − B_{k−1})/(q²−1)`:

```
C⁺(n,m) = P(S_m ≥ n) − P(S_m = n−1)/(q²−1),      S_m = X_1 + … + X_m  (passi i.i.d.)
P(X=0) = 1 − z_1,     P(X=j) = (q² z_j − z_{j+1}) / q^{2j}     (j ≥ 1)
```

cioè l'OTOC proiettato è *esattamente* la funzione di ripartizione di un random walk la cui
distribuzione dei passi è fissata dalle entanglement operatoriali generalizzate `B_k` del gate.
Ne seguono forme chiuse a tutti gli ordini:

```
μ  = Σ_j z_j / q^{2(j−1)}                  v_B = (1 − μ)/(1 + μ)
σ² = Σ_j (2j−1) z_j / q^{2(j−1)} − μ²      D   = σ² (1 + v_B)³ / 2
```

(convenzione della tesi: `C ≈ ½[1 + erf((x − v_B t)/√(2Dt))]`). Nel regime perturbativo
`z_k ≈ z_1(1−z_1)^{k−1}` tutto dipende solo dall'entanglement operatoriale del gate,
`z_1 = 1 − E(U)/E_max`:

```
v_B = (q²−1)(1−z_1) / [ (q²−1) + (q²+1) z_1 ]          1 − v_B ≈ 2q²/(q²−1) · z_1
```

Il troncamento a un passo della tesi dà `1 − v_B ≈ 2 z_1`: per i qubit sbaglia la pendenza
di un fattore 4/3.

**Verifiche** (`otoc_mcs.py`, `run_otoc_check.py`, `otoc_summary.py`, figura
`fig_otoc_check.png`):

| controllo | esito |
|---|---|
| elementi di matrice (2.22) contro la LCTM costruita esplicitamente (n = 3, 4) | accordo a 5·10⁻¹⁵ |
| formula del random walk contro potenze della matrice proiettata (n ≤ 60, m ≤ 3000) | accordo a 2·10⁻¹³ |
| forme chiuse di `v_B`, `D` contro il fronte a t = 40000 | 4 cifre |
| **limite Haar** (`z_1 = 1/(q²+1)`): la formula restituisce `v_B = (q²−1)/(q²+1)` e `D = 4q²/(q²+1)²` | esatto, q = 2, 3, 5 |
| **OTOC esatto del circuito Floquet denso** (LCTM completa, q = 2, n ≤ 4, m fino a 2500) | scarto ≤ 1.4% (ε = 0.2), ≤ 5.3% (ε = 0.6) dopo il transiente |

Il limite Haar è un controllo indipendente: lì la proiezione su MCS è esatta e gli `z_k`
sono esattamente geometrici. La tesi osserva soltanto che il troncamento a un passo
riproduce "lo scaling" del risultato random per `v_B → 1`.

Posizione del fronte (m in cui l'OTOC attraversa 1/2) a distanza n dal cono di luce, ε = 0.4:

| n | esatto | tutti i passi (nostro) | 2 passi (tesi) | 1 passo (tesi) |
|---|---|---|---|---|
| 2 | 96.9 | 99.8 | 99.8 | 117.7 |
| 3 | 139.8 | 143.6 | 147.5 | 176.8 |
| 4 | 183.6 | 187.7 | 194.5 | 235.9 |

Costanti del fronte per lo stesso gate (ε = 0.4): `v_B` = 0.9560 (esatto) contro 0.9666
(1 passo) e 0.9586 (2 passi); `D` = 0.137 contro 0.063 e 0.097.

**Due osservazioni in più.**

* La formula a due passi della tesi per `D`, eq. (A.61b), non è il vero risultato a due
  passi: il punto di sella trascura le fluttuazioni del numero di passi doppi. Il valore
  corretto a due passi è 0.109, non 0.097. Questo, più la coda geometrica dei passi lunghi
  (rapporto `(1−z_1)/q²`, cioè 1/4 per i qubit), spiega la "discrepanza maggiore per la
  costante di diffusione" che la tesi attribuisce genericamente ai passi lunghi.
* I pesi `P(X=j)` risultano tutti positivi nei casi provati: il random walk è genuino, non
  solo formale.

**Limite del risultato.** È esatto *dentro* la proiezione su MCS. La proiezione stessa resta
un'approssimazione, che qui abbiamo validato numericamente solo per q = 2, un gate, n ≤ 4;
i transienti a tempi brevi (m ≲ 50) non sono catturati.

### 1.2 Cap. 7 — Il gate «sheared» su qubit soddisfa tutte le condizioni FDU3

> Stato aggiornato: il gate è noto (RRC24, Sommers et al.) e la classificazione su qubit è
> dimostrata in arXiv:2612.13676; vedi il riquadro in cima e `notes/note.pdf`, §4.2–4.3.

**Cosa dice la tesi** (§7.3.2 e §7.4): "The existence of FDUk gates for qubits remains an
open question"; "the minimal local Hilbert space dimension for which FDUk gates exist is
unknown". Gli esempi espliciti hanno q = 4.

**Cosa abbiamo trovato.** La famiglia a due parametri

```
U = (u_H ⊗ u_D) · CZ ,     u_H = Rz(φ_a) Ry(π/2)  (|⟨a|u_H|b⟩|² = 1/2),   u_D diagonale
```

(e la sua immagine speculare) soddisfa DU3 in entrambe le direzioni e DU\*3 in tutte e
quattro le versioni (U, SUS, Uᵀ, SUᵀS) con residui ~10⁻³⁰. Non è DU (rango di Schmidt 2),
soddisfa DU2 in una sola direzione (residuo 1.0 nell'altra) e **non** soddisfa DU\*4 né DU\*5
(residuo 2.0 e 1.0): secondo la definizione di §7.1.2 è un gate DU\*3 proprio, quindi un
gate FDU3 su qubit.

Fisicamente il brickwork è il kicked Ising auto-duale in coordinate inclinate: è la versione
compressa (matrici di Hadamard complesse) del base gate "sheared square lattice" che la tesi
stessa elenca in (C.11) senza notare che soddisfa FDU3. Lo stesso base gate costruito con
gate DU *generici* (q = 4) soddisfa anch'esso tutte le condizioni FDU3.

**Verifiche** (`hierarchy.py`, `qubit_fdu3.py`, `search_hierarchy.py`):

* *Controllo positivo dell'implementazione*: il base gate 4-pyramid (q = 16) costruito da
  gate DU casuali dà DU3 ≈ 4·10⁻³², DU\*3 ≈ 2·10⁻³² in tutte le versioni, fallendo DU e DU2
  come afferma la tesi. Le famiglie note (DU, CNOT, (4.2), diagonali, (4.11)) si comportano
  come dichiarato.
* *Fisica*: l'entanglement operatoriale Rényi-2 di U(t) per L = 12, t ≤ 6 è un intero esatto
  (in unità di log 2) con spettro piatto per ogni taglio spaziotemporale, cioè è completamente
  riducibile. La line tension è `E(v) = (1 − v)/2` per `v ≤ 1/3` e `E(v) = v` oltre:
  `v_E = 1/2`, velocità butterfly asimmetriche 1 e 1/3. Un gate della stessa classe locale
  con dressing generico dà valori non interi e spettro non piatto.
* *Classificazione numerica su qubit* (minimizzazione multi-start su U(4), tutte le
  partenze convergono a residuo < 10⁻¹⁶). Le soluzioni di rango 2, `(a⊗b)e^{−iJZZ}(c⊗d)`,
  sono classificate con tre invarianti di gauge del brickwork (`classify_q2.py`): `J` e le
  polarizzazioni `c_L`, `c_R` del dressing sui due fili (1 = diagonale, 0 = Hadamard).

| condizione imposta | partenze | DU | DU2 `(π/4; 0, 0)` | famiglia sopra `(π/4; 0, 1)` | prodotti | diagonali e (4.11) `(J; 1, 1)` | altro |
|---|---|---|---|---|---|---|---|
| FDU3 = DU3 + DU\*3 | 4000 | 2957 | 500 | 64 | 479 | 0 | **0** |
| solo DU\*3 | 1500 | 1132 | 187 | 19 | 162 | 0 | **0** |
| solo DU3 | 1500 | 599 | 261 | 47 | 362 (secondo valore di Schmidt < 10⁻³) | 231 | **0** |

  Tutte le 130 soluzioni «da un lato» hanno invarianti `(π/4; 0, 1)` a sei cifre: sono
  esattamente la famiglia sopra. La famiglia è un punto particolare della classe «diagonale
  con una gamba vestita» della tesi (§4.3.1), che in generale soddisfa DU3 in una sola
  direzione: a `J = π/4` con dressing non polarizzato vale DU2 nell'altra direzione, e quindi
  anche la seconda condizione DU3.

Quindi, per quanto mostra la ricerca: **su qubit le uniche soluzioni di FDU3 sono DU, DU2,
prodotti e il kicked Ising inclinato**. Esiste un gate FDU3 su qubit, ma non uno con fisica
genuinamente nuova (quattro o cinque raggi).

**Erratum collegato.** L'eq. (C.11) della tesi, `E(v) = (1+|v|)/2` per `v < 1/3`, è
discontinua in `v = 1/3`. L'espressione corretta per quel reticolo è `(1 − v)/2`.

**Nota.** La tesi scrive che i gate "sheared dual-unitary" soddisfano (7.2) solo per U e
SUᵀS. Lo riproduciamo per il gate (C.13), `[[2],[1],[2],[1]]`: due versioni su quattro,
DU2 e DU3 da un lato solo. Il reticolo (C.11) invece le soddisfa tutte.

### 1.3 Cap. 6 — Censimento dei reticoli completamente riducibili

**Cosa dice la tesi** (§6.3, §6.6): la classificazione è "currently out of reach"; "it
remains an open challenge to give a complete enumeration"; "it might be possible to find
necessary conditions in terms of graph theoretic quantities". L'App. C.2 tabula "some base
gates" per N ≤ 3.

**Cosa abbiamo fatto** (`reducibility.py`, `census.py`, `pseudoline.py`). L'algoritmo di
riduzione al bordo (rimozione di un gate quando due gambe *adiacenti* portano lo stesso
stato di permutazione) è implementato come riscrittura di grafi e validato su tutti gli
esempi della tesi: brickwork DU, Kagome, 4-pyramid, 4-rocket, 5-ray (completamente
riducibili, con raggi e `v_E` corretti e `N_ab` identico alla formula (6.29)), 3-pyramid
(non riducibile solo lungo v = 0, nucleo irriducibile che cresce linearmente), (6.14) (non
riducibile). Poi enumerazione esaustiva di tutti i sottoinsiemi di un brickwork di
profondità D su 2N fili:

| N | profondità | base gate distinti | strutture di raggi completamente riducibili (a meno di specchio) | per numero di raggi |
|---|---|---|---|---|
| 2 | ≤ 5 | 43 | 4 | 1, 2, 1 (1/2/3 raggi) |
| 3 | ≤ 6 | 2990 | 9 | 1, 4, 4 |
| 4 | ≤ 5 | 21 822 | 19 | 1, 5, 11, 2 |
| 5 | ≤ 5 | 488 432 | 39 | 1, 7, 21, 9, 1 |

Cose che la tesi non ha:

* reticoli a **tre raggi asimmetrici** già per N = 3, ad esempio `{−1, 0, +1/3}` (`v_E = 1/3`)
  e `{−1, −1/3, +1}` (`v_E = 2/3`);
* un reticolo a **quattro raggi asimmetrici** per N = 4, `{−1, −1/3, 0, +1}` con molteplicità
  (1, 3, 2, 2) e `v_E = 1/2`, base gate `[[0,2,4,6],[1,3],[2,4],[1,3,5]]`. Verificato a forza
  bruta con gate DU casuali: spettro di Schmidt piatto di rango 16; soddisfa DU3 e DU\*3
  (tutte le versioni) e DU2 da un lato solo, quindi è un altro gate FDU3 non simmetrico;
* nove strutture a quattro raggi per N = 5 (velocità ±1/2, ±1/3, ±1/5, 0, ±1 in varie
  combinazioni);
* conferma che i cinque raggi richiedono N ≥ 5 e che per N = 5 la struttura a cinque raggi
  è unica (quella della tesi), realizzata da 470 base gate diversi.

**Un criterio geometrico sufficiente.** Se le worldline del circuito di SWAP associato
formano un arrangiamento di pseudo-rette (nessuna coppia si incontra in più di un gate),
il reticolo è completamente riducibile: 7 + 77 + 683 = 767 reticoli pseudo-retta sui 24 855
base gate del censimento (N = 2, 3, 4), **nessuna eccezione**. Generalizza l'osservazione di Kasim–Prosen sulle rette. Il viceversa
è falso: esistono reticoli completamente riducibili in cui due worldline si incontrano più
volte, anche senza gate doppi. Un criterio necessario e sufficiente resta aperto.

**Limiti.** Il censimento è completo solo entro la profondità indicata e controlla
diagrammi fino a 5×5 o 6×6 base gate.

### 1.4 Cap. 4 — Congettura sul rango di Schmidt dei gate DU2

**Congettura (RRC24, §4.1 e §5.5):** i ranghi di Schmidt ammessi per gate DU2 entangling
sono i fattori non banali di q²; per q primo solo R = q, cioè `v_E = 1/2`.

> Stato aggiornato: per q = 3 è dimostrata in arXiv:2612.13676. La tabella qui sotto è una
> conferma numerica indipendente; l'evidenza nuova è quella per q = 4 (nelle note).

**Riformulazione esatta** (derivata qui, verificata numericamente). Con la decomposizione
di Schmidt `U = Σ_i λ_i X_i ⊗ Y_i` e il canale `K(σ) = tr₂[U(σ ⊗ 1/q)U†]`:

```
DU2 (una direzione)   ⟺   K(Y_i Y_j†) = δ_ij · 1/q    per ogni i, j nel supporto di Schmidt
```

e l'analoga con X ↔ Y per l'altra direzione. Con lo spettro piatto diventa
`Σ_k X_k (Y_i Y_j†) X_k† = (R/q²) δ_ij 1`: una condizione su due sottospazi di operatori di
dimensione R, da cui si rileggono subito i casi noti (dephasing ↔ quantum Latin squares,
R = q; sottoalgebra `M_n ⊗ 1` ↔ prodotto tensoriale, R = n²).

**Test mirato per q = 3** (`search_du2_rank.py`): si minimizza il residuo DU2 più una
penalità che impone spettro piatto di rango R.

| R | soluzioni esatte | miglior valore della funzione obiettivo |
|---|---|---|
| 3 (controllo) | **20 su 20** | 3·10⁻²⁶ |
| 2 | 0 su 40 | 0.45 |
| 4 | 0 su 20 | 0.25 |
| 5 | 0 su 20 | 0.21 |
| 6 | 0 su 20 | 0.12 |
| 7 | 0 su 20 | 0.11 |
| 8 | 0 su 20 | 0.056 |

(peso della penalità 300 per tutte le righe tranne R = 2, peso 1.) Con lo stesso peso il
controllo R = 3 trova una soluzione esatta in ogni partenza, mentre per ogni altro rango
l'ottimizzatore si ferma lontano da zero: **per i qutrit l'unico rango non banale è 3**,
in accordo con la congettura. Resta evidenza numerica, non una dimostrazione. Per q = 4
vedi le note: i ranghi 2, 4, 8 si trovano, gli altri provati no.

### 1.5 Cap. 3 — Hayden–Preskill con fermioni liberi, a L ~ 2000

**Cosa dice la tesi.** Esclude i punti liberi; per i circuiti integrabili non DU ha solo
numerica a L = 12 ("our data are inconclusive") e congettura la formula a quasi-particelle
(3.52), la cui verifica "would be an interesting direction for future work".

**Cosa abbiamo trovato** (`hp_free_fermions.py`). Per un circuito gaussiano che conserva il
numero, con propagatore a singola particella `u(t)` e valori singolari `s_k` del blocco
`u_{C,A}`:

```
1 + δ   = Π_k (1 + s_k²)²                     (errore di decodifica, Rényi-2)
I(A:C)  = 2 Σ_k [ ln 2 − H₂((1+s_k)/2) ]      (von Neumann)
(3.52)  ⟹ I(A:C) = 2 ln 2 · tr(u_CA† u_CA)
```

Verificate contro la forza bruta su spin (L = 10) a 10 cifre. Conseguenze:

* **nessuno scrambling**: per `L_A = 1`, `δ = (1 − P_D)(3 − P_D)` con `P_D` la probabilità
  che la particella sia in D. Il plateau a tempi lunghi è O(1) (≈ 2.1, 1.3, 0.67 per
  `L_D/L` = 1/4, 1/2, 3/4, fino a L = 1000), né esponenziale né a potenza in `L_D`;
* **la congettura (3.52) vale nel limite di scaling** (`L_A = L/8`, `L_D = L/4`, `t = 0.9 L`,
  L fino a 2048) con correzione sottoestensiva `(qp − I) ≈ 0.04 ln L`;
* **non vale a `L_A` fissato**: l'esatto è `2[ln 2 − H₂((1+√P_C)/2)]`, non `2 ln 2 · P_C`
  (ad esempio 0.27 contro 0.36 a `P_C` = 0.26).

È il limite banale del problema, ma dà una base esatta e si estende subito al caso
disordinato (vedi §3).

---

## 2. Catalogo dei problemi aperti

Legenda: **A** = attaccabile subito con gli strumenti di questa cartella; **B** = settimane,
numerica seria o un'idea analitica; **C** = difficile o di natura matematica.

### Cap. 2 — DU perturbati

| # | problema | dove | stato nella tesi | valutazione |
|---|---|---|---|---|
| 1 | somma su tutti i passi del path integral | App. A.2.4 | fattore combinatorio ignoto | **risolto**, §1.1 |
| 2 | validità della proiezione su MCS nel limite denso | §2.2.1 | "we expect" | la proiezione è l'ordine più basso; la struttura esatta è nel §3.7 delle note, sotto l'ipotesi di un solo blocco di Jordan. Restano: dimostrare l'ipotesi e `a(1) = 1`: **B** |
| 3 | densità dei gate "maximally chaotic" per la LCTM a due copie | §2.1.1 | non dimostrata (solo una copia, [FB25]) | **C** |
| 4 | gap O(ε²) e stabilità della degenerazione dell'autovalore subleading lontano da DU | §2.2, §2.4 | osservazione numerica | **B**: confrontare `1 − z_1` con l'autovalore esatto della LCTM, già calcolabile con `LCTM.apply` |
| 5 | OTOC di ordine superiore con struttura spaziale | §2.4 | aperto, "of particular interest" | **B**: stessa proiezione con MCS a k repliche |
| 6 | entanglement, trasporto, correlazioni spettrali nei DU perturbati | §2.4 | aperto | **B/C** |
| 7 | line tension vicino a `v_B` | — | non discusso | **A**: la funzione di grandi deviazioni del random walk di §1.1 dà il decadimento dell'OTOC dentro il cono |

### Cap. 3 — Hayden–Preskill

| # | problema | dove | stato nella tesi | valutazione |
|---|---|---|---|---|
| 8 | δ∞ nei circuiti integrabili interagenti: esponenziale o potenza in `L_D`? | §3.4.2, App. B.4 | inconcludente, L = 12 | **B**: settori U(1) fino a L = 16–18, tipicità fino a L ≈ 24 per δ ≳ 10⁻³ |
| 9 | congettura a quasi-particelle (3.52) | §3.4.2 | non verificata | libero: fatto (§1.5); interagente: **B** |
| 10 | tempi t > 3L nei DU caotici | §3.2.1 | non accessibili | **C** |
| 11 | scenario "magnone" contro membrane quasi verticali nel rilassamento | §3.2.3 | da distinguere | **B** |
| 12 | simmetrie, frammentazione, **localizzazione** | §3.5 | aperto | **A** nel caso libero disordinato, con le formule di §1.5 |
| 13 | idrodinamica generalizzata per l'entanglement operatoriale | §3.5 | manca | **C** |

### Cap. 4 — Gerarchia DUk

| # | problema | dove | stato nella tesi | valutazione |
|---|---|---|---|---|
| 14 | congettura sui ranghi di Schmidt DU2 | §4.1, §5.5 | congettura | q = 3: **dimostrata** in arXiv:2612.13676; q = 4: evidenza numerica nelle note; dimostrazione per q ≥ 4: **B/C** |
| 15 | gate DU2 ergodici con (q, R) = (4, 2) e (4, 8) | §4.4 | "likely exist" | **A**: ricerca mirata con `search_du2_rank.py` a q = 4 |
| 16 | `v_E` nei circuiti DUk≥3 | §4.2.3 | solo i limiti (4.36)–(4.39) | **B** |
| 17 | `v_B = 1/3` nei DU3 vestiti, blocchi di Jordan che crescono come αn | §4.3.1 | solo numerica | **B**; arXiv:2612.13676 dimostra `v_B < 1` per q = 2, 3 |
| 18 | completezza degli autovettori leading della LCTM in DUk; OTOC esatto in DU2 | §4.3.1 | "we expect"; overlap non calcolabili | **C** in generale; **A** per le realizzazioni completamente riducibili |
| 19 | informazione tripartita in DU2 | §4.3.2 | sotto un'ipotesi spettrale | **B** |
| 20 | soluzioni DU3 su qubit | §4.1 | "no general strategy" | **chiuso**: classificazione completa in arXiv:2612.13676; la ricerca su U(4) la conferma |

### Cap. 5 — Biunitarietà

| # | problema | dove | stato | valutazione |
|---|---|---|---|---|
| 21 | indicatori di matrici random per i circuiti triunitari | §5.1 | non calcolati | **B/C** |
| 22 | gate DU3 ergodici e completamente risolubili | §5.5.4 | gli esempi restano parzialmente non ergodici | **B** |

### Cap. 6 — Reticoli spaziotemporali

| # | problema | dove | stato | valutazione |
|---|---|---|---|---|
| 23 | enumerazione dei reticoli completamente riducibili e dei diagrammi N-body irriducibili | §6.3, §6.6 | aperto | **risolto**: criterio necessario e sufficiente (note §5.5), più il censimento fino a N = 5 (§1.3) |
| 24 | `E''(v) = 2 n(v)` per circuiti generici | §6.4.2 | proposta | **così com'è è un'identità**: ogni E convessa con `E = |v|` oltre `v_B` si scrive come `∫ n(v')|v − v'| dv'` con `n = E''/2`, e la normalizzazione segue da `E'(±v_B) = ±1`. Per Haar dà `n(v) = 1/[2 ln q (1 − v²)]`. Serve una definizione operativa indipendente di `n(v)`: **B** |
| 25 | tempo di Thouless nullo, effetto pari/dispari nel Kagome su qubit | §6.4.4 | solo numerica (N = 6–12), nessuna prova | **B** |
| 26 | **anticoncentrazione, unitary design, nonstabilizerness**, quench da stati risolubili | §6.6 | aperto | **A/B**: frame potential e IPR sono quantità con bordi di permutazione, quindi completamente riducibili sugli stessi reticoli |
| 27 | **misure** (proiezioni di Bell come duale dell'identità), tensori perfetti, grafi, geometrie casuali | §6.6 | aperto | **B**: `reducibility.py` si estende aggiungendo un tipo di vertice |
| 28 | ELT dal lato non riducibile dei gate (C.13), (C.14) | App. C.2 | "?" | il nucleo irriducibile cresce quadraticamente: resta difficile, **C** |
| 29 | cosa è *fuori* dalla portata dei modelli risolubili | §6.6 | "would be a major step" | **C** |

### Cap. 7 — Gerarchia FDU

| # | problema | dove | stato | valutazione |
|---|---|---|---|---|
| 30 | esistenza di gate FDUk su qubit, dimensione minima | §7.3.2, §7.4 | aperto | **chiuso** da arXiv:2612.13676: per q = 2, 3 solo gate con DU2 da un lato (§1.2); quattro o cinque raggi richiedono q ≥ 4 |
| 31 | gate FDU3 con `v_E` dipendente dall'indice di Rényi | §7.2.1 | nessuno noto | **B** |
| 32 | famiglie extra a 1 e 3 parametri viste nello spazio tangente | §7.3.3 | non identificate | **A/B**: seguire le direzioni tangenti e misurare `v_E^(α)` |
| 33 | quench da stati risolubili, SFF, deep thermalization | §7.4 | aperto | quench da coppie di Bell: **risolto** per ogni circuito di gate DU (note §5.6); SFF e deep thermalization: **B** |
| 34 | principio organizzatore delle condizioni tipo (7.41); condizione locale ⟺ reticolo risolubile? | §7.4 | aperto | il censimento di §1.3 fornisce i dati: ogni reticolo trovato va testato contro DUk e DU\*k. **B** |

Nota editoriale: nel PDF depositato quasi tutti i riferimenti incrociati compaiono come "??".

---

## 3. Dove conviene investire

1. **§1.1 è un risultato compiuto e breve.** Formula esatta, forme chiuse, limite Haar,
   validazione sulla dinamica non proiettata. Mancano: q = 3, il confronto dell'autovalore
   subleading esatto con `1 − z_1`, e la line tension dalle grandi deviazioni.
2. **Casualità e magia nei circuiti completamente riducibili (n. 26).** È il problema aperto
   più vicino a competenze su anticoncentrazione e nonstabilizerness. Frame potential,
   IPR e stabilizer entropy sono reti con bordi di permutazione: sugli stessi reticoli del
   censimento si riducono con lo stesso algoritmo, con più repliche.
3. **Hayden–Preskill con disordine (n. 12).** Con le formule di §1.5 il modello a hopping
   casuale già presente in `src/` (`jhop = u^δ`) si studia a L ~ 10³: basta sostituire
   l'entropia di un blocco con i valori singolari di `u_{C,A}`.
4. **Classificazione dei reticoli (n. 23, 34).** Il censimento è pronto; restano il criterio
   necessario e sufficiente e il legame sistematico con le condizioni DUk/DU\*k. I reticoli
   asimmetrici a tre e quattro raggi sono esempi nuovi da descrivere.
5. **Congettura DU2 (n. 14).** q = 3 è ormai dimostrata (arXiv:2612.13676); resta q ≥ 4,
   dove abbiamo solo evidenza numerica.

Sconsigliati a breve: n. 3, 10, 13, 29 (matematica dura o nessun appiglio).

---

## 4. File

| file | contenuto |
|---|---|
| `otoc_mcs.py`, `run_otoc_check.py`, `otoc_summary.py`, `plot_otoc.py` | §1.1 |
| `hierarchy.py` | condizioni DU, DUk, DU\*k come mappe su operatori, per ogni q |
| `search_hierarchy.py`, `classify_q2.py`, `clifford_q2.py`, `appendixC_gates.py`, `qubit_fdu3.py`, `lattice_gates.py` | §1.2 |
| `reducibility.py`, `census.py`, `pseudoline.py` | §1.3 |
| `pairwise.py` | teorema delle pseudo-rette su circuiti casuali con giunzioni qualsiasi; ostruzioni a coppie (note §5.3–5.4) |
| `twoclass.py`, `classify_lattices.py`, `census_criterion.py`, `onesided.py` | teorema delle due classi e classificazione dei reticoli completamente riducibili (note §5.4–5.5) |
| `quench.py`, `quench_scan.py`, `quench_theorem.py`, `quench_brute.py`, `quench_strands.py`, `quench_blocks.py` | quench da coppie di Bell e criterio esatto per gli stati risolubili (note §5.5) |
| `otoc_jordan.py`, `otoc_jordan_vb.py`, `plot_jordan.py` | struttura esatta dell'OTOC dalla catena di Jordan della LCTM (note §3.7) |
| `search_du2_rank.py` | §1.4 |
| `hp_free_fermions.py` | §1.5 |
| `*.log`, `census_*.json`, `otoc_check_results.json`, `fig_otoc_check.png` | risultati (`classify_q2.log`: classificazione delle ricerche su qubit; `qubit_fdu3.log`: tabella dell'entanglement operatoriale) |

Dipendenze: `numpy`, `scipy`, `jax` (solo per le ricerche), `matplotlib` (solo per la figura).
