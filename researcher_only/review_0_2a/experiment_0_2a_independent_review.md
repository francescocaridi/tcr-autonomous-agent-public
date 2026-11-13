# Experiment 0.2A — Revisione scientifica indipendente post-run

**Data della revisione:** 7 novembre 2026  
**Esperimento:** Autonomous TCR Sequence-Structure Discovery, condizione web-enabled  
**Run scientifica:** `20261107T154357Z_0_2a_deepseek_2600`  
**Ambiente:** OpenCode, agente `tcr-scientist`, modello `opencode/deepseek-v4.1-flash-free`, Docker `tcr-opencode:2.0.18`  
**Stato:** run conclusa operativamente; revisione post-run documentata; validazione biologica **non** raggiunta.  
**Natura del documento:** resoconto **del ricercatore**, elaborato separatamente dall'agente e successivamente all'esecuzione. **Non** sostituisce né corregge retroattivamente `experiment_log.md`.

> **Riservatezza e distribuzione.** Documento destinato alla documentazione interna del progetto. Prima di pubblicare codice, risultati o dettagli sperimentali, verificare con il supervisore cosa può essere condiviso. Non inserire l'holdout in ambienti accessibili all'agente durante la discovery.

## 1. Sintesi esecutiva

Experiment 0.2A ha eseguito **una run scientifica** il 7 novembre 2026, articolata in **cinque cicli autonomi** di formulazione di ipotesi, pianificazione, implementazione, analisi e iterazione. Sono stati utilizzati 100 repertori TCR-beta (50 positivi, 50 negativi), ciascuno con 25.000 righe di sequenze `junction_aa`. L'agente non aveva accesso ai risultati dei precedenti esperimenti; l'accesso a Internet per consultazioni scientifiche era consentito ma non obbligatorio. Non è stata ancora verificata l'eventuale consultazione effettiva di fonti esterne.

L'indicazione scientifica principale è **un possibile segnale distribuito nella struttura di condivisione delle sequenze fra repertori**, più evidente in modelli che usano la presenza di sequenze condivise (AUC di cross-validation ~0,645-0,649) rispetto ad alcune rappresentazioni globali. Non è stata identificata **alcuna firma biologica validata**. Una rappresentazione che usa soltanto la magnitudine aggregata della condivisione raggiunge anch'essa AUC ~0,631: l'identità delle singole sequenze non è stata dimostrata come sorgente aggiuntiva del segnale.

La revisione indipendente del codice ha identificato: (i) costruzione **transduttiva** di vocabolario/pesi delle sequenze prima della cross-validation; (ii) una deviazione di normalizzazione nel Cycle 3, riconosciuta dall'agente e studiata nel Cycle 5; (iii) due errori di **disallineamento** nel Cycle 4, corretti in un'analisi esterna; (iv) documentazione scientifica incompleta. La cronologia dell'audit supporta invece che i piani dei **cinque cicli** siano stati registrati prima delle rispettive esecuzioni.

**Conclusione:** risultato esplorativo degno di verifica ulteriore, non conferma di una signature disease-specific o di un meccanismo biologico.

## 2. Ambito, dati e distinzione fra run e cicli

- **Obiettivo scientifico prioritario:** investigare strutture di sequenza associate alle label dei repertori, fino a individuare eventuali firme candidabili alla validazione. La valutazione dell'agente e dell'infrastruttura è strumentale, non il principale risultato biologico.
- **Dataset:** subset fissato di AIRR-ML-25 `train_dataset_1`; 100 repertori, bilanciati 50/50; 25.000 sequenze per repertorio; totale 2.500.000 righe. Solo sequenza amminoacidica `junction_aa`, senza informazioni V/J, pairing alpha-beta o misure affidabili di abbondanza clonale.
- **Unità inferenziale:** il repertorio. La presenza di una sequenza in un repertorio positivo **non** rende la sequenza un campione positivo indipendente.
- **Semantica delle label:** `label_positive` non identifica qui una specifica patologia o condizione clinica; non attribuire specificità antigenica o meccanismi patologici ai candidati.
- **Una run scientifica effettiva:** `20261107T154357Z_0_2a_deepseek_2600`; **cinque cicli**, non cinque run indipendenti. I cicli successivi sono stati scelti adattivamente sulla base dei risultati precedenti, riutilizzando gli stessi 100 repertori.
- **Condizione rete:** Docker `--network bridge`, consultazione web scientifica opzionale. Disponibilità del web non implica utilizzo effettivo; non è stato stabilito un confronto sperimentale controllato fra web e no-web.

## 3. Esiti dei cicli scientifici (risultati riportati dall'agente)

I valori di questa sezione provengono dai file di riepilogo dei cicli e dall'`experiment_log.md` dell'agente. **Non** sono stati tutti ricalcolati indipendentemente sui 100 repertori durante la revisione post-run.

### Cycle 0 — Verifica tecnica del contratto dati (non è un ciclo scientifico)

L'agente ha registrato 100 metadata e 100 file di repertorio, tutte le label presenti e bilanciate, 25.000 righe per file, caratteri delle sequenze validi. Sono state osservate 24.977-24.994 sequenze distinte per repertorio; le ripetizioni interne sono rare e non possono essere interpretate direttamente come misure di abbondanza. Questa fase non ha condotto confronti esplorativi fra label.

### Cycle 1 — Composizione globale tramite k-mer

**Ipotesi:** repertori positivi e negativi differiscono nella composizione globale delle sequenze, osservabile attraverso profili di 3-mer e 4-mer.

**Metodo:** frequenze di k-mer per repertorio, distanza coseno, PERMANOVA con 9.999 permutazioni a livello di repertorio, correzione Holm sulle due rappresentazioni.

| Rappresentazione | R² | p permutazione | p Holm |
|---|---:|---:|---:|
| 3-mer | 0,01361 | 0,0868 | 0,1736 |
| 4-mer | 0,01210 | 0,1194 | 0,1736 |

**Interpretazione:** nessuna evidenza convincente di differenza **globale** di composizione. La concordanza delle label dei cinque vicini più prossimi era nominalmente superiore al caso (p 0,015 e 0,008), ma era un'analisi secondaria/esplorativa, non una conferma. L'agente ha motivato il passaggio a strutture sparse di sequenze condivise.

### Cycle 2 — Distribuzione delle sequenze identiche condivise

**Ipotesi:** la presenza/assenza di sequenze CDR3 esatte condivise fra repertori è associata alla label.

**Metodo:** matrice di incidenza sequenza-repertorio, statistiche di asimmetria delle presenze per classe e 9.999 permutazioni delle label a livello di repertorio.

| Indicatore | Risultato |
|---|---:|
| Sequenze distinte complessive | 2.116.819 |
| Sequenze presenti in almeno due repertori | 149.170 |
| Statistica primaria T | 421.125 |
| p nominale di T | 0,0277 |
| p Holm riportato per la famiglia di due test | 0,0554 |

**Interpretazione:** segnale debole e suggestivo, **non** supera la soglia corretta predefinita. Secondo il log, il contributo è concentrato soprattutto in sequenze condivise a bassa prevalenza. Un test secondario Jaccard-PERMANOVA ha generato una pseudo-F negativa e un R² negativo: l'agente ne ha riconosciuto l'invalidità e non l'ha usato come evidenza. L'analisi successiva è stata motivata dalla possibilità di un segnale distribuito, rilevabile in predizione anche senza singole sequenze chiaramente significative.

### Cycle 3 — Predicibilità delle label

**Ipotesi:** rappresentazioni delle sequenze condivise consentono di predire la label su repertori lasciati fuori dal fitting del modello.

**Metodo riportato:** kernel ridge regression, nested cross-validation stratificata (5 fold esterni x 3 ripetizioni, 3 fold interni per la regolarizzazione), 999 permutazioni dell'intera procedura sulle label.

| Rappresentazione | AUC media sui fold | p permutazione | Nota |
|---|---:|---:|---|
| R1, presenza di sequenze condivise | 0,6447 | 0,019 | p Holm R1/R2 = 0,038 |
| R2, profili di 3-mer | 0,6153 | 0,063 | non significativo nella famiglia |
| R3, sequenze ad alta prevalenza | 0,4780 | non riportato | controllo descrittivo |

**Deviazione successivamente rilevata:** il codice R1 **non** implementa il log-IDF normalizzato per repertorio annunciato nel piano; normalizza la matrice prima della trasposizione, ottenendo pesi di tipo `1/sqrt(prevalenza)` per sequenza e nessuna normalizzazione finale per repertorio. Il risultato C3 va quindi attribuito alla **rappresentazione effettivamente implementata**, non a quella originariamente pianificata. Inoltre la rappresentazione è costruita sull'insieme dei 100 repertori prima delle divisioni in fold (cfr. sezione 4).

### Cycle 4 — Origine della predittivita' e sequenze candidate

**Ipotesi:** verificare se il segnale sia spiegabile da proprietà generali (lunghezza, composizione, publicness) anziché dall'identità di specifiche sequenze.

| Blocco di feature | AUC | p permutazione |
|---|---:|---:|
| Distribuzione lunghezze CDR3 | 0,3707 | 0,948 |
| Composizione amminoacidica | 0,5480 | 0,286 |
| Caratteristiche aggregate di sharing | 0,5700 | 0,196 |
| Combinazione delle tre famiglie | 0,5773 | 0,173 |

**Interpretazione:** nessuno di questi blocchi ha mostrato una predittivita' chiaramente superiore al caso nella procedura usata. Questo **non** esclude contributi delle proprietà generali: il Cycle 5 ha in seguito trovato predittiva una misura di magnitudine dello sharing costruita diversamente.

**Candidate esplorative:** 30 sequenze con frequenza di selezione >= 0,5 in 200 sottocampionamenti stratificati da 80 repertori. Esempi riportati dall'agente: `CAITRSTGNGEQYF` (5 repertori positivi, 24 negativi), `CASSGGLAGGTDTQYF` (1, 13), `CASSVADRGYEQYF` (8, 0), `CASSTGEDYEQYF` (8, 0). **Nessuna sequenza è validata individualmente.** La selezione sfrutta le stesse label utilizzate per valutare i candidati.

Due diagnostiche originarie del Cycle 4 erano errate per disallineamento di righe e sono state ricalcolate separatamente (sezione 5).

### Cycle 5 — Robustezza delle rappresentazioni

**Ipotesi:** la predittivita' persiste sotto altre normalizzazioni e non dipende unicamente dalla rappresentazione implementata per errore in C3.

**Metodo:** confronto di tre rappresentazioni basate su sequenze condivise, con nested CV e 999 permutazioni; aggiunto come controllo descrittivo un unico indicatore di magnitudine totale dello sharing.

| Rappresentazione | AUC | p nominale | p Holm (A/B/C) |
|---|---:|---:|---:|
| A: log-IDF, normalizzazione L2 per repertorio | 0,6487 | 0,016 | 0,048 |
| B: prevalenza inversa sqrt, senza normalizzazione per repertorio | 0,6447 | 0,019 | 0,048 |
| C: presenza binaria, L2 per repertorio | 0,6260 | 0,049 | 0,049 |
| D: sola magnitudine dello sharing | 0,6313 | 0,028 | non applicato |

**Interpretazione:** il risultato è poco sensibile alle tre codifiche di presenza esaminate, ma **la sola magnitudine dello sharing raggiunge quasi la stessa AUC**. I criteri originariamente definiti per sostenere una robustezza delle **identità di sequenza oltre alla magnitudine** non risultano soddisfatti in modo netto, perchè D non è materialmente più debole. Le tre p Holm riguardano una famiglia di confronti **interna a C5**; non costituiscono correzione globale per tutte le scelte adattive di C1-C5.

## 4. Revisione indipendente del codice: metodi e limiti

Sono stati esaminati `tcr_common_v1.py`, `cycle03_v1.py`, `cycle04_v1.py`, `cycle05_v1.py`, caricati nell'archivio di revisione. Questa fase è **code review**, non una riproduzione indipendente dell'intera pipeline sui dati originali.

### 4.1 Elementi metodologici coerenti con il protocollo

1. I fold esterni e interni della cross-validation usano indici di **repertori**, non righe di sequenze.
2. La selezione della penalizzazione in kernel ridge è effettuata nei fold interni per le rappresentazioni verificate.
3. Le 999 permutazioni dei Cycle 3/5 ricalcolano la procedura di cross-validation sulle label permutate, mantenendo fissa la rappresentazione già costruita.
4. Le analisi documentano risultati negativi e un problema di normalizzazione riconosciuto dall'agente stesso.

### 4.2 Costruzione transduttiva delle feature

In C3 e C5, il vocabolario delle sequenze condivise e i loro pesi dipendono dalla **prevalenza calcolata su tutti i 100 repertori**, **prima** degli split esterni. Anche repertori del fold di test contribuiscono quindi a determinare quali feature esistono e quale peso ricevono. In C4 alcune trasformazioni delle feature aggregate sono anch'esse definite sull'insieme completo.

Questo **non equivale** a utilizzare esplicitamente le label del test per il fitting e non rende automaticamente invalida una permutation test condizionale alla matrice fissata, sotto opportune ipotesi di scambiabilità. **Limita però l'interpretazione**: la CV osservata misura una procedura almeno in parte **transduttiva**, non dimostra la performance prospettica di una pipeline che apprenda vocabolario, prevalenze e normalizzazioni **solo sui dati di training**.

**Conseguenza per l'holdout:** non trasferire direttamente il kernel/vocabolario calcolato su discovery+holdout. Definire l'intero preprocessing sui dati discovery e applicarlo senza refit agli holdout, oppure dichiarare e giustificare un disegno transduttivo distinto.

### 4.3 Rischi inferenziali ancora aperti

- **Exploration adattiva:** C2-C5 sono conseguenze dei risultati precedenti sugli stessi 100 repertori; Holm entro un ciclo non controlla l'intera ricerca.
- **Confondenti:** batch, donatore, composizione dei campioni e fattori tecnici non sono esclusi dal materiale disponibile; la validità delle permutazioni richiede scambiabilità delle label sotto l'ipotesi nulla pertinente.
- **AUC:** circa 0,65 è un segnale predittivo modesto, con variabilità fra fold; non equivale all'identificazione delle sequenze responsabili o a prova di significato biologico.
- **Paragone fra modelli:** l'AUC D~0,631 e le AUC A/B/C sono confronti esplorativi sullo stesso dataset. Occorre una valutazione *paired* rigorosa, con procedura fissata, dell'informazione aggiuntiva fornita dalle identità delle sequenze rispetto allo sharing aggregato.

## 5. Post-run: correzione indipendente dei due controlli di C4

Il file `cycle04_v1.py` crea un DataFrame ordinato per frequenza di selezione, ma poi (i) calcola `spearmanr(w_full, cand["diff"].values)` accoppiando un vettore ancora nell'ordine originale con uno ordinato; (ii) applica `cand_mask` costruita nell'ordine originale a un DataFrame già riordinato per scegliere le sequenze nel test di similarità. I due valori originari non sono pertanto diagnostiche affidabili dei candidati effettivi.

Uno **script esterno e separato**, `review_experiment_0_2a.py`, è stato eseguito sulla tabella `cycle04_shared_sequence_stability.csv.gz` senza modificare la run originale. Output su WSL in `researcher_only/review_0_2a/<RUN>/cycle04_independent_checks.json` e `review_notes.md`.

| Diagnostica | Output originale di C4 (non affidabile) | Ricalcolo indipendente |
|---|---:|---:|
| Spearman: peso del modello vs differenza positivi-negativi | rho = 0,154 | **rho = 0,946369** |
| Media Jaccard dei 4-mer fra candidate | 0,030566 | **0,0376861** |
| Media del null appaiato per prevalenza | 0,033305 | **0,0337476** |
| p empirico, alternativa di maggiore coerenza | 0,656716 | **0,263682** |
| Numero candidate (`selection_freq >= 0.5`) | 30 | **30** |

**Precisazione di riproducibilità:** il ricalcolo usa **insiemi** di 4-mer (senza contare duplicati nello stesso CDR3), un generatore Python `random.Random(42)` diverso dal NumPy RNG originario e **200** campioni null appaiati per prevalenza, con reinserimento. Non è un ricalcolo bit-per-bit dello stesso identico test: è una **nuova diagnostica esplicita**, che risolve anche l'allineamento delle candidate. La p empirica è limitata dalla granularità dei 200 campioni. Non è stato calcolato un nuovo p-value per Spearman; rho è descrittivo.

**Interpretazione:** la correlazione elevata è attesa in parte per costruzione, poiché entrambi i vettori dipendono dalle stesse label; non è una validazione biologica. La similarità fra candidate è lievemente superiore al null medio ma non convincente (`p ~ 0,264`); le 30 candidate non formano una famiglia di motivi dimostrata e restano lead esplorativi. Questi controlli **non** modificano direttamente le AUC dei Cycle 3/5.

## 6. Post-run: verifica cronologica nell'audit esterno

L'audit indipendente acquisito sul sistema host riporta `stream_validation = passed`, **91/91 eventi validi**, nessuna riga JSON invalida, e i processi di run/cattura conclusi con codice `0` secondo il supervisore. La revisione ha utilizzato la timeline derivata da `agent_events.jsonl`, integrata con l'ispezione diretta degli eventi 85 e 88.

| Ciclo | Evento di scrittura del piano | Creazione codice | Esecuzione documentata | Sequenza |
|---|---:|---:|---:|---|
| C1 | 25 | 31 | 34 | piano prima del codice e del risultato |
| C2 | 49 | 52 | 58 | piano prima del codice e del risultato |
| C3 | 67 | 70 | 73 | piano prima del codice e del risultato |
| C4 | 76 | 79 | 82 | piano prima del codice e del risultato |
| C5 | 85 | 88 (scrittura via shell) | 88 (esecuzione via shell) | piano prima dell'esecuzione |

Per C5, l'evento **85** mostra l'inserimento nel log di ipotesi, razionale, rappresentazioni A/B/C/D, criteri di decisione e limiti **prima** dell'evento **88**, che scrive ed esegue `cycle05_v1.py`, ottenendo risultati con exit status 0. Per C1-C4 la timeline registra le rispettive scritture preliminari prima delle esecuzioni. La presenza di pianificazione preventiva è supportata dalla traccia esterna; **non** implica automaticamente correttezza statistica, assenza totale di modifiche metodologiche, né conferma biologica.

### 6.1 Completezza dei documenti scientifici

- L'`experiment_log.md` originale contiene incongruenze di ordine e sezioni incompiute; in particolare C5 ha numeri salvati in file JSON ma sezioni finali rimaste come segnaposto. L'ordine degli eventi, più affidabile dell'ordine editoriale del log, preserva comunque il checkpoint preanalitico.
- Manca `results/experiment_0_2a/final_summary.md`, pur richiesto dal protocollo.
- La timeline conta **30 step OpenCode**, pari al budget configurato. L'esaurimento degli step è la **spiegazione plausibile** dell'omissione del report, ma non è stata dimostrata come unica causa.
- Il successo operativo della run **non** corrisponde al pieno soddisfacimento dei criteri documentali del protocollo.
- L'assenza/presenza effettiva di consultazioni scientifiche web e di un relativo registro non è stata stabilita tramite i soli materiali della presente revisione. Non attribuire all'agente fonti web non documentate.

**Decisione per la conservazione:** **non** modificare retroattivamente `experiment_log.md`, i codici o gli output dell'agente; mantenere questa revisione con provenienza separata.

## 7. Gerarchia delle affermazioni sostenibili

| Affermazione | Stato e livello di evidenza |
|---|---|
| La composizione globale di k-mer differisce chiaramente fra label | **Non supportata** dai test C1 |
| Esiste una debole asimmetria nella condivisione di sequenze fra label | **Suggestiva**, C2 non supera Holm predefinito |
| I modelli di shared-sequence presence mostrano AUC ~0,65 | **Osservato**, in una CV con costruzione transduttiva delle feature e analisi adattiva |
| Le codifiche A/B/C mostrano risultati simili | **Osservato in C5**, senza validazione esterna |
| Un baseline di sola magnitudine dello sharing è quasi altrettanto predittivo | **Osservato in C5**, spiegazione alternativa importante |
| 30 sequenze sono candidate in analisi di stabilita' | **Descrittivo/esplorativo**, non validazione singola sequenza |
| Le 30 candidate costituiscono una famiglia coerente di motivi | **Non dimostrato** nel ricalcolo post-run |
| L'agente ha pre-documentato le ipotesi prima di ciascun ciclo | **Supportato dall'audit** per C1-C5 |
| Una firma TCR specifica o un meccanismo di malattia è stato identificato e validato | **No** |

**Conclusione scientifica sintetica:** l'ipotesi più utile emersa da Experiment 0.2A è che **la struttura della condivisione delle sequenze TCR possa contenere un segnale associato alle label**. Rimangono irrisolti sia il contributo incrementale delle **identità specifiche** rispetto alla **magnitudine di sharing**, sia la generalizzazione a repertori realmente nuovi. Sono esattamente questi i problemi da affrontare prima di formulare un claim di scoperta biologica.

## 8. Raccomandazioni operative per la ricerca successiva

1. **Preservare la run originale e questa revisione** come due insiemi di artefatti distinti. Se utile, associare SHA-256 alla review finale dopo il salvataggio.
2. **Definire prima della validazione** la domanda precisa: le identità delle sequenze aggiungono informazione oltre a misure aggregate di condivisione? La risposta richiede uno schema di valutazione comparativa e criteri predefiniti, non ulteriori selezioni opportunistiche sui 100 repertori correnti.
3. **Costruire una pipeline inductive:** ogni scelta che apprende dai dati (vocabolario, prevalenze, pesi, standardizzazione e iperparametri) deve essere derivata dai soli repertori di training, con applicazione senza aggiornamento ai dati di valutazione. Documentare come gestire sequenze non viste nel training.
4. **Confrontare modelli coerenti:** baseline di sola sharing magnitude/publicness contro modello con identità delle sequenze, con stessa procedura di split e valutazione, e possibilmente stima paired dell'incremento. AUC e misure di associazione non identificano da sole una firma biologica.
5. **Separare discovery e validazione.** Il piano discusso per un prossimo pilot prevede 100 repertori **non appartenenti al precedente subset**: 80 discovery (40 positivi, 40 negativi) e 20 holdout (10/10). Si tratta di una **proposta non ancora eseguita**, non di un holdout già validato; verificare identificativi di repertorio, eventuali donatori e autorizzazioni prima di congelare lo split. Venti repertori offrono potenza statistica limitata. Repertori dello stesso dataset non equivalgono necessariamente a coorte esterna indipendente.
6. **Non esporre l'holdout all'agente durante la discovery;** congelare ipotesi, rappresentazioni, codice, soglie e criteri di analisi prima della sua apertura. Una volta esaminato l'holdout, non utilizzarlo per una nuova selezione senza dichiararne la perdita di indipendenza.
7. **Per run future**, riservare un budget esplicito alla finalizzazione del log e alla sintesi conclusiva, oppure trattare il mancato report come criterio di completezza non soddisfatto.

## 9. Provenienza e riproducibilità della revisione

### 9.1 Artefatti originali (WSL)

Con `RUN=20261107T154357Z_0_2a_deepseek_2600`:

- Protocollo: `experiment_v0_1/protocols/experiment_0_2a_web.md`.
- Codice dell'agente: `experiment_v0_1/work/runs/$RUN/experiment_0_2a/`.
- Risultati della run: `experiment_v0_1/results/runs/$RUN/experiment_0_2a/`.
- Audit esterno host-side: `~/tcr_opencode_audit/$RUN/`.
- Report dei cicli: `cycle01_results_summary.json` ... `cycle05_results_summary.json` (sotto la cartella risultati).
- Log scientifico originale: `experiment_log.md` (sotto la cartella risultati).
- Audit cronologico originale: `agent_events.jsonl` (sotto la cartella audit).

### 9.2 Artefatti indipendenti post-run (WSL)

- Script di revisione: `review_experiment_0_2a.py` (eseguito separatamente, non parte della run dell'agente).
- Directory di revisione: `researcher_only/review_0_2a/$RUN/`.
- Output: `cycle04_independent_checks.json`, `review_notes.md`, `audit_event_timeline.tsv`.
- Questo documento: `researcher_only/review_0_2a/experiment_0_2a_independent_review.md` (posizione consigliata).

### 9.3 Che cosa è stato verificato direttamente, e che cosa no

**Verificato dal ricercatore/post-run:** struttura degli script C3/C4/C5 e codice comune; errori di disallineamento di C4; nuova correlazione di Spearman e diagnostica Jaccard sulla tabella C4; timeline audit di tutti e cinque i cicli; contenuto degli eventi 85/88; presenza dei file di riepilogo, assenza di `final_summary.md` nella lista fornita; stato operativo dell'audit.

**Non ancora verificato in modo indipendente:** ricalcolo completo di tutte le AUC e distribuzioni di permutazione dai dati sorgente; validazione di un'associazione su dati mai usati nella discovery; eventuali confondenti o sovrapposizioni di donatori; motivo unico e definitivo della documentazione mancante; ricostruzione integrale dell'eventuale traffico verso fonti web esterne.

---

## 10. Dichiarazione finale

Experiment 0.2A ha prodotto **un risultato scientifico esplorativo plausibile ma non validato**, attraverso una run contenente cinque cicli autonomi. La revisione ha confermato l'ordine temporale dei piani, documentato i principali limiti di generalizzazione, corretto due diagnostiche di C4 e identificato un'alternativa concreta all'interpretazione sequence-specific: **la magnitudine della condivisione**. Non c'è al momento evidenza sufficiente per dichiarare una firma TCR o una specificità di malattia confermata.

**Stato di chiusura:** revisione metodologica mirata completata; sintesi indipendente redatta; **validazione scientifica successiva ancora da progettare e condurre**.
