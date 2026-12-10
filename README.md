# PreDati_Waveform
Analisi forme d'onda con calcolo carica corretta e polarità segnale

In `main_general.py`, `eff_Q` vale 1 se `q_sig` supera `soglia_Q` per un
canale positivo oppure se è inferiore a `-soglia_Q` per un canale negativo.
La soglia nel file di configurazione è un valore positivo; l'uguaglianza alla
soglia non è considerata efficiente.

## Display delle forme d'onda

Con ROOT e un ambiente grafico disponibili, dalla cartella contenente
`display_waveform.C` avviare:

```bash
root -l 'display_waveform.C("/percorso/al/file.root")'
```

Il file ROOT deve essere prodotto da `main_general.py` e contenere il TTree
`events`. Per scegliere subito un evento si possono indicare anche `RunNumber`
ed `EvtNmb`, ad esempio:

```bash
root -l 'display_waveform.C("/percorso/al/file.root", 1, 23)'
```

Senza questi parametri viene mostrata la prima coppia run/evento disponibile
in ordine numerico. Nel campo sotto i grafici, inserire due interi
separati da spazio (ad esempio `1 23`) e premere Invio. Premere Invio con il
campo vuoto per cercare `EvtNmb + 1` nello stesso run. Se l'evento non esiste
o la coppia run/evento è duplicata, viene mostrato un messaggio e la selezione
resta invariata.

I canali fisici vengono individuati dai rami del file ROOT: la finestra crea
automaticamente un riquadro per ciascuno, anche se i loro numeri non sono
consecutivi. I grafici mostrano `V - bck` rispetto al tempo. Un canale assente
nell'evento è indicato nel suo riquadro.
Le forme d'onda visualizzate sono quelle salvate nel ROOT e possono essere
decimate; le variabili stampate nel terminale sono invece quelle calcolate dal
programma sui punti originali. Ad esempio, con la configurazione attuale il
display mostrerà i canali 1, 2 e 4.
