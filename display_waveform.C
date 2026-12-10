#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLeaf.h>
#include <TLatex.h>
#include <TPad.h>
#include <TTree.h>
#include <TGClient.h>
#include <TGFrame.h>
#include <TGLabel.h>
#include <TGTextEntry.h>
#include <TRootEmbeddedCanvas.h>
#include <RQ_OBJECT.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

class DisplayWaveform {
    RQ_OBJECT("DisplayWaveform")

public:
    struct Canale {
        int id = 0;
        std::vector<float> *tempo = nullptr;
        std::vector<float> *tensione = nullptr;
        bool disponibile = false;
    };

private:
    TFile *file_;
    TTree *tree_;
    TGMainFrame *finestra_;
    TRootEmbeddedCanvas *canvas_;
    TGTextEntry *input_;
    TGLabel *stato_;
    std::vector<Canale> canali_;
    std::map<std::pair<int, int>, Long64_t> eventi_;
    int run_ = -1;
    int evento_ = -1;

    void Messaggio(const std::string &testo) {
        stato_->SetText(testo.c_str());
        finestra_->Layout();
        std::cout << testo << std::endl;
    }

    void DisegnaAssente(int canale, const char *motivo) {
        TLatex testo;
        testo.SetNDC();
        testo.SetTextSize(0.055);
        testo.DrawLatex(0.12, 0.60, Form("Canale %d", canale));
        testo.SetTextSize(0.04);
        testo.DrawLatex(0.12, 0.48, motivo);
    }

    void StampaParametri(int canale) {
        static const char *parametri[] = {
            "npts", "npts_orig", "pol", "bck", "bck_sig",
            "bck_ave_run", "bcksig_ave_run", "vmax", "vmin",
            "tmax", "tmin", "q_bck", "q_sig", "q_tot", "q_peak",
            "q_peak_empty", "eff_V", "t_eff_V", "eff_Q", "eff_5rm",
            "t_eff_5rm"
        };
        std::cout << "\nCanale " << canale << ":\n";
        for (const char *parametro : parametri) {
            TLeaf *leaf = tree_->GetLeaf(Form("%s%d", parametro, canale));
            std::cout << "  " << parametro << " = ";
            if (leaf)
                std::cout << std::setprecision(8) << leaf->GetValue();
            else
                std::cout << "non disponibile nel file";
            std::cout << '\n';
        }
    }

public:
    DisplayWaveform(TFile *file, TTree *tree) : file_(file), tree_(tree) {
        TLeaf *run = tree_->GetLeaf("RunNumber");
        TLeaf *evento = tree_->GetLeaf("EvtNmb");
        for (Long64_t i = 0; i < tree_->GetEntries(); ++i) {
            run->GetBranch()->GetEntry(i);
            evento->GetBranch()->GetEntry(i);
            auto chiave = std::make_pair(static_cast<int>(run->GetValue()),
                                         static_cast<int>(evento->GetValue()));
            auto risultato = eventi_.emplace(chiave, i);
            if (!risultato.second)
                risultato.first->second = -1;
        }

        std::set<int> id_canali;
        auto *branches = tree_->GetListOfBranches();
        for (int i = 0; i < branches->GetEntries(); ++i) {
            std::string nome = branches->At(i)->GetName();
            std::string suffisso;
            if (nome.compare(0, 4, "Time") == 0)
                suffisso = nome.substr(4);
            else if (nome.compare(0, 4, "npts") == 0)
                suffisso = nome.substr(4);
            else if (nome.compare(0, 1, "V") == 0)
                suffisso = nome.substr(1);
            if (suffisso.empty() ||
                suffisso.find_first_not_of("0123456789") != std::string::npos)
                continue;
            char *fine = nullptr;
            long id = std::strtol(suffisso.c_str(), &fine, 10);
            if (*fine == '\0' && id > 0 && id <= INT_MAX)
                id_canali.insert(static_cast<int>(id));
        }
        canali_.resize(id_canali.size());
        size_t indice = 0;
        for (int ch : id_canali) {
            Canale &canale = canali_[indice++];
            canale.id = ch;
            auto *tempo = tree_->GetBranch(Form("Time%d", ch));
            auto *tensione = tree_->GetBranch(Form("V%d", ch));
            if (tempo && tensione && tree_->GetLeaf(Form("bck%d", ch))) {
                int t = tree_->SetBranchAddress(Form("Time%d", ch), &canale.tempo);
                int v = tree_->SetBranchAddress(Form("V%d", ch), &canale.tensione);
                canale.disponibile = t >= 0 && v >= 0;
                if (!canale.disponibile)
                    std::cerr << "Impossibile leggere i vettori del canale " << ch << '\n';
            }
        }

        finestra_ = new TGMainFrame(gClient->GetRoot(), 1100, 850);
        finestra_->SetCleanup(kDeepCleanup);
        finestra_->SetWindowName("Display forme d'onda");
        finestra_->Connect("CloseWindow()", "DisplayWaveform", this, "Chiudi()");
        canvas_ = new TRootEmbeddedCanvas("forme_onda", finestra_, 1100, 760);
        finestra_->AddFrame(canvas_, new TGLayoutHints(kLHintsExpandX | kLHintsExpandY));

        auto *istruzioni = new TGLabel(finestra_,
            "Scrivi RunNumber e EvtNmb separati da spazio e premi Invio; Invio vuoto: evento + 1");
        finestra_->AddFrame(istruzioni, new TGLayoutHints(kLHintsLeft, 8, 8, 4, 2));
        input_ = new TGTextEntry(finestra_);
        finestra_->AddFrame(input_, new TGLayoutHints(kLHintsExpandX, 8, 8, 2, 2));
        input_->Connect("ReturnPressed()", "DisplayWaveform", this, "InterpretaInput()");
        stato_ = new TGLabel(finestra_, "Inserisci run ed evento.");
        finestra_->AddFrame(stato_, new TGLayoutHints(kLHintsLeft, 8, 8, 2, 6));
        finestra_->MapSubwindows();
        finestra_->Resize(finestra_->GetDefaultSize());
        finestra_->MapWindow();
        if (!canali_.empty()) {
            int colonne = static_cast<int>(std::ceil(std::sqrt(canali_.size())));
            int righe = static_cast<int>((canali_.size() + colonne - 1) / colonne);
            canvas_->GetCanvas()->Divide(colonne, righe);
        }
        input_->SetFocus();
    }

    ~DisplayWaveform() {
        tree_->ResetBranchAddresses();
        delete finestra_;
        delete file_;
    }

    void Chiudi() { delete this; }

    void MostraPrimo() {
        for (const auto &elemento : eventi_) {
            if (elemento.second >= 0) {
                Mostra(elemento.first.first, elemento.first.second);
                return;
            }
        }
        Messaggio("Nessuna coppia run/evento univoca disponibile.");
    }

    void Mostra(int run, int evento) {
        auto trovato = eventi_.find(std::make_pair(run, evento));
        if (trovato == eventi_.end()) {
            Messaggio(Form("Run %d, evento %d non trovato.", run, evento));
            return;
        }
        if (trovato->second < 0) {
            Messaggio(Form("Run %d, evento %d compare piu' volte: selezione ambigua.",
                           run, evento));
            return;
        }
        if (tree_->GetEntry(trovato->second) <= 0) {
            Messaggio(Form("Errore di lettura del run %d, evento %d.", run, evento));
            return;
        }

        run_ = run;
        evento_ = evento;
        std::cout << "\n========== Run " << run << ", evento " << evento;
        if (auto *globale = tree_->GetLeaf("GlobalNmb"))
            std::cout << " (GlobalNmb " << static_cast<int>(globale->GetValue()) << ")";
        std::cout << " ==========\n";

        TCanvas *c = canvas_->GetCanvas();
        if (canali_.empty()) {
            c->cd();
            gPad->Clear();
            TLatex testo;
            testo.SetNDC();
            testo.DrawLatex(0.12, 0.5, "Nessun canale trovato nel file");
            std::cerr << "Nessun canale trovato nel file.\n";
        }
        for (size_t i = 0; i < canali_.size(); ++i) {
            auto &canale = canali_[i];
            int ch = canale.id;
            c->cd(static_cast<int>(i + 1));
            gPad->Clear();
            if (!canale.disponibile) {
                DisegnaAssente(ch, "Canale non disponibile nel file");
                std::cout << "\nCanale " << ch << ": non disponibile nel file.\n";
                continue;
            }
            if (!canale.tempo || !canale.tensione ||
                canale.tempo->size() != canale.tensione->size()) {
                DisegnaAssente(ch, "Vettori mancanti o di lunghezza diversa");
                std::cerr << "\nCanale " << ch << ": vettori mancanti o incompatibili.\n";
                continue;
            }
            if (canale.tempo->empty()) {
                DisegnaAssente(ch, "Nessuna forma d'onda per questo evento");
                std::cout << "\nCanale " << ch << ": nessuna forma d'onda per questo evento.\n";
                continue;
            }
            double bck = tree_->GetLeaf(Form("bck%d", ch))->GetValue();
            auto *grafico = new TGraph(static_cast<int>(canale.tempo->size()));
            grafico->SetBit(kCanDelete);
            for (size_t j = 0; j < canale.tempo->size(); ++j)
                grafico->SetPoint(static_cast<int>(j), (*canale.tempo)[j],
                                  (*canale.tensione)[j] - bck);
            grafico->SetTitle(Form("Canale %d - run %d, evento %d;Tempo (s);V - bck (V)",
                                   ch, run, evento));
            grafico->SetLineColor(kBlue + 1);
            grafico->Draw("AL");
            StampaParametri(ch);
        }
        c->Modified();
        c->Update();
        Messaggio(Form("Run %d, evento %d. Invio: evento %d.", run, evento,
                       evento == INT_MAX ? evento : evento + 1));
    }

    void InterpretaInput() {
        std::string testo = input_->GetText();
        input_->SetText("");
        std::istringstream parser(testo);
        parser >> std::ws;
        if (parser.eof()) {
            if (run_ < 0)
                Messaggio("Inserisci prima RunNumber ed EvtNmb.");
            else if (evento_ == INT_MAX)
                Messaggio("Impossibile incrementare il numero di evento.");
            else
                Mostra(run_, evento_ + 1);
        } else {
            int run, evento;
            std::string extra;
            if (!(parser >> run >> evento) || (parser >> extra) || run < 0 || evento < 0)
                Messaggio("Inserisci due interi non negativi: RunNumber EvtNmb.");
            else
                Mostra(run, evento);
        }
        input_->SetFocus();
    }
};

void display_waveform(const char *nomefile = "output_meno_analisi.root",
                      int run = -1, int evento = -1) {
    if ((run == -1) != (evento == -1) || run < -1 || evento < -1) {
        std::cerr << "Specificare entrambi RunNumber ed EvtNmb, interi non negativi.\n";
        return;
    }
    TFile *file = TFile::Open(nomefile, "READ");
    if (!file || file->IsZombie()) {
        std::cerr << "Impossibile aprire il file ROOT: " << nomefile << '\n';
        delete file;
        return;
    }
    TTree *tree = nullptr;
    file->GetObject("events", tree);
    if (!tree || !tree->GetLeaf("RunNumber") || !tree->GetLeaf("EvtNmb")) {
        std::cerr << "TTree events, RunNumber o EvtNmb non presenti nel file.\n";
        delete file;
        return;
    }
    if (tree->GetEntries() == 0) {
        std::cerr << "Il TTree events non contiene eventi.\n";
        delete file;
        return;
    }
    auto *display = new DisplayWaveform(file, tree);
    if (run == -1)
        display->MostraPrimo();
    else
        display->Mostra(run, evento);
}
