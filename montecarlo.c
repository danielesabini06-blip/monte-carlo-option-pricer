#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

//vogliamo calcolare il valore atteso in forma chiusa. payoff semplici
    //partiamo col generare N //
//

double unif(void){
    return ((rand()+1.0)/(RAND_MAX+2.0));
}

double gauss(void){
    double U1, U2, Z;
    double pi = acos(-1.0);
    U1=unif();
    U2=unif();
    Z = sqrt(-2.0 * log(U1))*cos(2*pi*U2);
    return Z;
}

//generatori fatti//

//calcolo payoff//
double payoff(double St, double K){
    double valore;
    if(St>K){
        valore=St-K;
    }else{
        valore=0;
    }
    return valore;
}

//calcolo prezzo//
double prezzo(double Z, double S0, double o, double r, double T){
    double St;
    St=S0*exp((r-(o*o)/2)*T+o*sqrt(T)*Z);
    return St;
}

//stima//
double stima(double S0, double K, double o, double r, double T, long N){
    long i;
    double C, I=0;
    for(i=0; i<N; i++){
        double Z=gauss();
        double St=prezzo(Z, S0, o, r, T);
        double P=payoff(St, K);
        I=I+P;
    }
    C=exp(-r*T)*(I/N);
    return C;
}

//controllo: Black-Scholes//

//funzione di ripartizione della normale standard//
double Phi(double x){
    return 0.5*erfc(-(x/sqrt(2)));
}

//funzione black-scholes//
double bs(double S0, double K, double o, double r, double T){
    double C_bs, d1, d2;
    d1=(log(S0/K)+(r+(o*o)/2)*T)/(o*sqrt(T));
    d2=d1-o*sqrt(T);
    C_bs = S0*Phi(d1) - K*exp(-r*T)*Phi(d2);
    return C_bs;
}

/* Scrivere N valori di Z nel file z.txt, uno per riga */
void salva_Z(long N){
    FILE *f = fopen("z.txt", "w");
    if (f == NULL) {
        printf("Errore: non riesco a creare z.txt\n");
        return;
    }
    for (long i=0; i<N; i++){
        fprintf(f, "%f\n", gauss());
    }
    fclose(f);
}

void salva_St(double S0, double o, double r, double T, long N){
    FILE *f = fopen("st.txt", "w");
    if (f == NULL) {
        printf("Errore: non riesco a creare st.txt\n");
        return;
    }
    for(long i=0; i<N; i++){
        double Z=gauss();
        double St=prezzo(Z, S0, o, r, T);
        fprintf(f, "%f\n", St);
    }
    fclose(f);
}

void salva_payoff(double S0, double K, double o, double r, double T, long N){
    FILE *f = fopen("payoff.txt", "w");
    if (f == NULL) {
        printf("Errore: non riesco a creare payoff.txt\n");
        return;
    }
    for(long i=0; i<N; i++){
        double Z=gauss();
        double St=prezzo(Z, S0, o, r, T);
        double P=payoff(St, K);
        fprintf(f, "%f\n", P);
    }
    fclose(f);
}

/* Scrivere in conv.txt la stima Monte Carlo "fotografata" a vari N:
   ogni riga contiene   n   stima   semiampiezza_intervallo_95%   */
void salva_convergenza(double S0, double K, double o, double r, double T, long N){
    FILE *f = fopen("conv.txt", "w");
    if (f == NULL) {
        printf("Errore: non riesco a creare conv.txt\n");
        return;
    }
    double sconto = exp(-r * T);
    double somma = 0, somma_q = 0;   /* somma dei payoff e dei loro quadrati */
    long prossimo = 10;              /* prossimo n in cui scrivere una riga */

    for (long i = 0; i < N; i++) {
        double Z  = gauss();
        double St = prezzo(Z, S0, o, r, T);
        double P  = sconto * payoff(St, K);
        somma   = somma + P;
        somma_q = somma_q + P * P;

        long n = i + 1;              /* giri fatti finora */
        if (n == prossimo || n == N) {
            double m    = somma / n;                                /* stima attuale */
            double s    = sqrt((somma_q - n * m * m) / (n - 1));    /* deviazione standard */
            double semi = 1.96 * s / sqrt(n);                       /* semiampiezza 95% */
            fprintf(f, "%ld %f %f\n", n, m, semi);
            prossimo = (long)(prossimo * 1.2) + 1;                  /* passo moltiplicativo */
        }
    }
    fclose(f);
}

/* ===== GRAFICI (comandi per gnuplot (AI, first time with gnuplot srry)) ===== */

#define GNUPLOT "/opt/homebrew/bin/gnuplot -persist"

/* Istogramma (normalizzato a densita) dei numeri contenuti in `file`, uno per riga.
   curva: formula gnuplot da disegnare sopra, per esempio "exp(-x*x/2)/sqrt(2*pi)",
          oppure NULL se non serve nessuna curva. */
void istogramma(const char *file, const char *titolo, const char *asse_x,
                double larghezza, long N, const char *curva){
    FILE *gp = popen(GNUPLOT, "w");
    if (gp == NULL) {
        printf("Errore: non riesco ad avviare gnuplot\n");
        return;
    }
    fprintf(gp, "set title '%s'\n", titolo);
    fprintf(gp, "set xlabel '%s'\n", asse_x);
    fprintf(gp, "set ylabel 'densita'\n");
    fprintf(gp, "set style fill solid 0.5\n");
    fprintf(gp, "set grid\n");
    fprintf(gp, "w = %f\n", larghezza);
    fprintf(gp, "bin(x) = w * (floor(x / w) + 0.5)\n");
    fprintf(gp, "plot '%s' using (bin($1)):(1.0 / (%ld * w)) smooth freq with boxes title 'simulazione'", file, N);
    if (curva != NULL) {
        fprintf(gp, ", %s lw 2 title 'curva teorica'", curva);
    }
    fprintf(gp, "\n");
    pclose(gp);
}

/* Grafico della convergenza. Il file deve avere 3 colonne per riga:
   N   stima_Monte_Carlo   semiampiezza_intervallo_95%
   (se non hai ancora l'intervallo, metti 0 nella terza colonna) */
void grafico_convergenza(const char *file, double prezzo_bs){
    FILE *gp = popen(GNUPLOT, "w");
    if (gp == NULL) {
        printf("Errore: non riesco ad avviare gnuplot\n");
        return;
    }
    fprintf(gp, "set title 'Convergenza della stima Monte Carlo'\n");
    fprintf(gp, "set xlabel 'N (scala logaritmica)'\n");
    fprintf(gp, "set ylabel 'prezzo della call'\n");
    fprintf(gp, "set logscale x\n");
    fprintf(gp, "set grid\n");
    fprintf(gp, "set style fill transparent solid 0.25 noborder\n");
    fprintf(gp, "plot '%s' using 1:($2-$3):($2+$3) with filledcurves title 'intervallo 95%%', "
                "'' using 1:2 with lines lw 2 title 'Monte Carlo', "
                "%f with lines dt 2 lw 2 title 'Black-Scholes'\n", file, prezzo_bs);
    pclose(gp);
}

int main(void){
    /*dati dell'opzione*/
    double S0, K, o, r, T;
    long N;

    printf("Prezzo dell'azione oggi S0 (> 0): ");
    scanf("%lf", &S0);
    if (S0 <= 0) {
        printf("Errore: S0 deve essere maggiore di 0.\n");
        return 1;
    }

    printf("Strike K (> 0): ");
    scanf("%lf", &K);
    if (K <= 0) {
        printf("Errore: K deve essere maggiore di 0.\n");
        return 1;
    }

    printf("Volatilita' sigma (> 0, es. 0.2 = 20%%): ");
    scanf("%lf", &o);
    if (o <= 0) {
        printf("Errore: sigma deve essere maggiore di 0.\n");
        return 1;
    }

    printf("Tasso risk-free r (es. 0.05 = 5%%): ");
    scanf("%lf", &r);

    printf("Scadenza T (> 0, in anni): ");
    scanf("%lf", &T);
    if (T <= 0) {
        printf("Errore: T deve essere maggiore di 0.\n");
        return 1;
    }

    printf("Numero di scenari N (>= 2): ");
    scanf("%ld", &N);
    if (N < 2) {
        printf("Errore: N deve essere almeno 2.\n");
        return 1;
    }

    long M = 100000;   /* scenari per gli istogrammi */
    printf("\n");

    srand(42);

    /* ----- prezzi ----- */
    double C_mc = stima(S0, K, o, r, T, N);
    double C_bs = bs(S0, K, o, r, T);
    printf("Prezzo Monte Carlo (N = %ld): %f\n", N, C_mc);
    printf("Prezzo Black-Scholes:            %f\n", C_bs);
    printf("Differenza:                      %f\n", C_mc - C_bs);

    /* ----- grafici ----- */
    salva_Z(M);
    istogramma("z.txt", "Le Z generate da gauss()", "Z", 0.1, M, "exp(-x*x/2)/sqrt(2*pi)");

    salva_St(S0, o, r, T, M);
    istogramma("st.txt", "Prezzo azione a scadenza", "S_T", S0 / 50, M, NULL);

    salva_payoff(S0, K, o, r, T, M);
    istogramma("payoff.txt", "Payoff della call", "payoff", S0 / 100, M, NULL);

    salva_convergenza(S0, K, o, r, T, N);
    grafico_convergenza("conv.txt", C_bs);

    return 0;
}