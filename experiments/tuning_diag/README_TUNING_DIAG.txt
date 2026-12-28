TUNING DEL PROBLEMA DIAGONALE A.2
=================================

Scopo
-----
Questi script confrontano configurazioni di parametri per il problema A.2
con Hessiana diagonale. Usano le derivate esatte e il punto iniziale
suggerito x0 = (1,...,1). I tre script NCG eseguono NCG Polak-Ribiere.
Lo script Newton esegue Modified Newton.

I CSV vengono scritti in questa cartella:
experiments/tuning_diag/tuning_diag_csv/

Gli script registrano i risultati e identificano configurazioni candidate.
Non scelgono automaticamente i parametri definitivi del progetto.

1. Modified Newton
------------------
Script: tuning_modified_newton_diag/tuning_dig_newton_mod.m
Dimensioni: n = 2, 1000, 100000.

Prova tutte le 27 combinazioni del prodotto cartesiano:
- beta: 1e-3, 1e-5, 1e-1dev
- rho: 0.5, 0.25, 0.75
- c1: 1e-4, 1e-2, 1e-1

Per ciascuna dimensione, quindi, prova 3 x 3 x 3 = 27 configurazioni.
Gli altri parametri di Modified Newton restano ai valori restituiti da
default_params('modified_newton'). Il tipo di derivate è exact e il punto
iniziale è suggested. La tolleranza assoluta aggiuntiva sul valore della
funzione rispetto al minimo teorico è tol_f = 1e-8.

Una configurazione è marcata converged se il runner segnala convergenza e
la norma del gradiente esatto finale è inferiore a tolgrad. È marcata
minimum se, oltre a convergere, il valore e la diagonale dell'Hessiana sono
finiti, la minima componente diagonale è positiva e l'errore sul valore
minimo teorico è al più tol_f.

Per ogni combinazione viene scritta una riga TEST. Per ciascuna dimensione
viene poi scritta una riga BEST con la configurazione valida che richiede
meno iterazioni e, a parità, meno passi totali di backtracking. Se nessuna
configurazione è valida, viene scritta NO_VALID.

CSV: tuning_diag_csv/tuning_diag_newton.csv
Il file viene sovrascritto a ogni esecuzione. Le colonne sono separate da
punto e virgola e i numeri decimali usano la virgola.

2. NCG Polak-Ribiere, n = 2
---------------------------
Script: tuning_ncg_diag/tuning_diag_cg_n2.m

Prova il prodotto cartesiano:
- alpha0: 1, 0.5, 0.25
- rho: 0.5, 0.25, 0.75
- c1: 1e-4, 1e-3, 1e-2
- kmax: valore predefinito
- tolgrad: valore predefinito

Sono 3 x 3 x 3 x 1 x 1 = 27 combinazioni, più una riga iniziale con la
configurazione predefinita. Il CSV contiene quindi 28 righe di risultati.
btmax e restart restano ai valori predefiniti.

3. NCG Polak-Ribiere, n = 1000
-------------------------------
Script: tuning_ncg_diag/tuning_diag_cg_n1000.m

Prova il prodotto cartesiano:
- alpha0: 0.001, 0.0005, 0.002
- rho: 0.5, 0.25
- c1: 1e-4, 1e-2
- kmax: 5000, 10000
- tolgrad: 1e-6, 1e-4, 1e-3

Sono 3 x 2 x 2 x 2 x 3 = 72 combinazioni, più una riga iniziale con la
configurazione predefinita. Il CSV contiene quindi 73 righe di risultati.
btmax e restart restano ai valori predefiniti.

4. NCG Polak-Ribiere, n = 100000
--------------------------------
Script: tuning_ncg_diag/tuning_diag_cg_n100000.m

Prova il prodotto cartesiano:
- alpha0: 5e-5, 1e-4
- rho: 0.25, 0.5
- c1: 1e-2, 1e-4
- kmax: 2000, 5000
- tolgrad: 1e-6, 1e-3, 1e-2

Sono 2 x 2 x 2 x 2 x 3 = 48 combinazioni, più una riga iniziale con la
configurazione predefinita. Il CSV contiene quindi 49 righe di risultati.
btmax e restart restano ai valori predefiniti.

I tre script NCG scrivono rispettivamente:
- tuning_diag_csv/tuning_diag_cg_n2.csv
- tuning_diag_csv/tuning_diag_cg_n1000.csv
- tuning_diag_csv/tuning_diag_cg_n100000.csv

Prima di scrivere ciascun CSV, lo script elimina l'eventuale file precedente
con lo stesso nome. Le righe di dati usano il punto e virgola come separatore
e la virgola come separatore decimale.

Controlli NCG
------------
Per ogni risultato gli script registrano iterazioni, valore finale della
funzione, norma del gradiente, errore rispetto al minimo teorico, gap
periodico dal minimo, minima componente diagonale dell'Hessiana, passi di
backtracking, restart e tempo. I campi Converged, PD e Minimum riportano
rispettivamente la verifica di convergenza, la positività della diagonale
dell'Hessiana e il superamento dei controlli numerici combinati.

Nota sui nomi e sulle esecuzioni
--------------------------------
Il file Modified Newton conserva il nome storico tuning_dig_newton_mod.m.
I file NCG conservano i nomi tuning_diag_cg_n2.m,
tuning_diag_cg_n1000.m e tuning_diag_cg_n100000.m.
Gli script eseguono vere ottimizzazioni quando lanciati. I CSV vengono
sovrascritti o cancellati e ricreati secondo le regole sopra.
