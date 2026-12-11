#!/usr/bin/env python3
"""
Zadanie 1 - kryptoanaliza szyfru afinicznego e(x) = (ax + b) mod 26 metodą analizy
częstości liter (wykład 2, przykład 2.10). Litery jako liczby: A=0, B=1, ..., Z=25.

Uruchomienie:
  python kryptoanaliza_afiniczna.py szyfruj 11 5 "English text"   # szyfrogram dla kolegi
  python kryptoanaliza_afiniczna.py analizuj "SZYFROGRAM"         # kryptoanaliza
  python kryptoanaliza_afiniczna.py analizuj                      # przykład 2.10 z wykładu
Analiza zapisuje też wykres histogramu do pliku histogram.png (wymaga: pip install matplotlib).
"""
import sys
from itertools import combinations

LITERY = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"

# Tabela 2.1 - prawdopodobieństwo wystąpienia liter w języku angielskim
CZESTOSC_ANG = {
    'A': 0.082, 'B': 0.015, 'C': 0.028, 'D': 0.043, 'E': 0.127, 'F': 0.022,
    'G': 0.020, 'H': 0.061, 'I': 0.070, 'J': 0.002, 'K': 0.008, 'L': 0.040,
    'M': 0.024, 'N': 0.067, 'O': 0.075, 'P': 0.019, 'Q': 0.001, 'R': 0.060,
    'S': 0.063, 'T': 0.091, 'U': 0.028, 'V': 0.010, 'W': 0.023, 'X': 0.001,
    'Y': 0.020, 'Z': 0.001,
}

SZYFROGRAM_Z_WYKLADU = "FMXVEDKAPHFERBNDKRXRSREFMORUDSDKDVSHVUFEDKAPRKDLYEVLRHHRH"

# Próg chi^2 na literę: tekst angielski daje ok. 0,1-0,5, nonsens powyżej 1,0
PROG_CHI2_NA_LITERE = 0.6


def rozszerzony_euklides(a, b):
    """Zwraca (d, x, y), gdzie d = NWD(a, b) oraz a*x + b*y = d."""
    if b == 0:
        return a, 1, 0
    d, x, y = rozszerzony_euklides(b, a % b)
    return d, y, x - (a // b) * y


def nwd(a, b):
    return rozszerzony_euklides(a, b)[0]


def odwrotnosc_mod(a, m=26):
    """a^(-1) mod m albo None, gdy NWD(a, m) != 1."""
    d, x, _ = rozszerzony_euklides(a % m, m)
    return x % m if d == 1 else None


def na_liczbe(litera):
    return ord(litera.upper()) - ord('A')


def na_litere(liczba):
    return LITERY[liczba % 26]


def tylko_litery(tekst):
    """Usuwa spacje, cyfry i interpunkcję."""
    return "".join(z for z in tekst.upper() if z in LITERY)


class SzyfrAfiniczny:
    def __init__(self, a, b):
        self.a, self.b = a % 26, b % 26
        self.a_odwr = odwrotnosc_mod(self.a)
        if self.a_odwr is None:
            raise ValueError(f"Błędny klucz: NWD({a}, 26) = {nwd(a, 26)} != 1 "
                             "(a musi być nieparzyste i różne od 13).")

    def szyfruj(self, tekst):
        return "".join(na_litere(self.a * na_liczbe(z) + self.b) for z in tylko_litery(tekst))

    def deszyfruj(self, szyfrogram):
        return "".join(na_litere(self.a_odwr * (na_liczbe(z) - self.b)) for z in szyfrogram).lower()

    def wzor_deszyfrowania(self):
        # d(y) = a'(y - b) = a'y - a'b  (postać jak na slajdzie: 9y - 19)
        return (f"d(y) = {self.a_odwr}(y - {self.b}) mod 26"
                f" = ({self.a_odwr}y - {self.a_odwr * self.b % 26}) mod 26")


def policz_litery(tekst):
    czestosci = dict.fromkeys(LITERY, 0)
    for z in tekst.upper():
        czestosci[z] += 1
    return czestosci


def chi_kwadrat(tekst):
    """Odległość rozkładu liter tekstu od tabeli 2.1 (im mniejsza, tym bardziej angielski)."""
    n = len(tekst)
    czestosci = policz_litery(tekst)
    return sum((czestosci[z] - n * p) ** 2 / (n * p) for z, p in CZESTOSC_ANG.items())


def klucze_z_hipotezy(x1, y1, x2, y2):
    """Rozwiązania (a, b) układu  a*x1 + b = y1,  a*x2 + b = y2  (mod 26)."""
    roznica_x, roznica_y = (x1 - x2) % 26, (y1 - y2) % 26
    return [(a, (y1 - a * x1) % 26) for a in range(26) if a * roznica_x % 26 == roznica_y]


def opis_obliczen(p1, c1, p2, c2):
    """Obliczenia dla jednej hipotezy krok po kroku."""
    x1, y1, x2, y2 = na_liczbe(p1), na_liczbe(c1), na_liczbe(p2), na_liczbe(c2)
    roznica_x, roznica_y = (x1 - x2) % 26, (y1 - y2) % 26
    linie = [
        f"Hipoteza: {c1} jest szyfrem litery {p1.lower()}, {c2} jest szyfrem litery {p2.lower()}",
        f"    {x1}a + b = {y1}  (mod 26)",
        f"    {x2}a + b = {y2}  (mod 26)",
        f"  Odejmujemy równania: {x1 - x2}a = {y1 - y2}  ->  {roznica_x}a = {roznica_y}  (mod 26)",
    ]
    odwr = odwrotnosc_mod(roznica_x)
    if odwr is not None:
        linie.append(f"  {roznica_x}^(-1) = {odwr}, więc a = {roznica_y}*{odwr} mod 26 = "
                     f"{roznica_y * odwr % 26}")
    else:
        linie.append(f"  NWD({roznica_x}, 26) = {nwd(roznica_x, 26)} != 1, więc {roznica_x} nie ma "
                     f"odwrotności - sprawdzamy a = 0..25")
    rozwiazania = klucze_z_hipotezy(x1, y1, x2, y2)
    if not rozwiazania:
        linie.append("  Układ nie ma rozwiązania - hipoteza odrzucona.")
    for a, b in rozwiazania:
        ocena = "dopuszczalny" if nwd(a, 26) == 1 else "NIEDOPUSZCZALNY"
        linie.append(f"  b = ({y1} - {x1}*{a}) mod 26 = {b}  ->  (a, b) = ({a}, {b}), "
                     f"NWD({a}, 26) = {nwd(a, 26)} -> {ocena}")
    return "\n".join(linie)


def wypisz_histogram(czestosci, n):
    print("HISTOGRAM CZĘSTOŚCI LITER SZYFROGRAMU")
    print("  lit. ile    %    | wykres                         | tab. 2.1")
    for z in LITERY:
        print(f"  {z}   {czestosci[z]:3d}  {100 * czestosci[z] / n:5.1f} | "
              f"{'#' * czestosci[z]:<30} | {CZESTOSC_ANG[z]:.3f}")


def rysuj_histogram(czestosci, n, plik="histogram.png"):
    """Wykres: (a) histogram liter szyfrogramu, (b) porównanie posortowanych częstości z tabelą 2.1."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("Brak biblioteki matplotlib - wykres pominięty (instalacja: pip install matplotlib)")
        return
    ranking_szyfr = sorted(LITERY, key=lambda z: (-czestosci[z], z))
    ranking_ang = sorted(LITERY, key=lambda z: -CZESTOSC_ANG[z])
    niebieski, szary = "#2b7bd6", "#a9a8a3"
    fig, (g1, g2) = plt.subplots(2, 1, figsize=(12, 9))

    g1.bar(list(LITERY), [czestosci[z] for z in LITERY], width=0.7, color=niebieski)
    for z in ranking_szyfr[:5]:
        g1.annotate(str(czestosci[z]), (LITERY.index(z), czestosci[z]), xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom")
    g1.set_title(f"(a) Histogram liter szyfrogramu (n = {n}); najczęstsze: "
                 f"{', '.join(ranking_szyfr[:5])}", loc="left")
    g1.set_ylabel("liczba wystąpień")

    pozycje = range(12)
    g2.bar([i - 0.2 for i in pozycje], [czestosci[z] / n for z in ranking_szyfr[:12]], 0.4,
           color=niebieski, label="szyfrogram (posortowany)")
    g2.bar([i + 0.2 for i in pozycje], [CZESTOSC_ANG[z] for z in ranking_ang[:12]], 0.4,
           color=szary, label="j. angielski, tabela 2.1 (posortowany)")
    g2.set_xticks(list(pozycje))
    g2.set_xticklabels([f"{c}\n{p.lower()}" for c, p in zip(ranking_szyfr, ranking_ang[:12])])
    g2.set_title("(b) Porównanie rozkładów: najczęstsza litera szyfrogramu to kandydat na „e”, "
                 "druga na „t”", loc="left")
    g2.set_ylabel("częstość względna")
    g2.set_xlabel("pozycja w rankingu: litera szyfrogramu (góra) / litera angielska (dół)")
    g2.legend(frameon=False)

    for g in (g1, g2):
        g.spines["top"].set_visible(False)
        g.spines["right"].set_visible(False)
        g.grid(axis="y", color="#e6e6e6")
        g.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(plik, dpi=120)
    plt.close(fig)
    print(f"Wykres histogramu zapisano w pliku: {plik}")


def zlam_szyfrogram(szyfrogram):
    n = len(szyfrogram)
    czestosci = policz_litery(szyfrogram)
    wypisz_histogram(czestosci, n)

    # ranking liter szyfrogramu (remis -> alfabetycznie, jak na wykładzie) i języka angielskiego
    top_szyfr = sorted(LITERY, key=lambda z: (-czestosci[z], z))[:6]
    top_ang = sorted(LITERY, key=lambda z: -CZESTOSC_ANG[z])[:6]
    print(f"\nNajczęstsze w szyfrogramie: {' '.join(top_szyfr)}   |   "
          f"w angielskim: {' '.join(top_ang).lower()}")
    print(f"Tekst uznajemy za angielski, gdy chi^2 <= {PROG_CHI2_NA_LITERE * n:.1f}")

    print("\nSPRAWDZANE HIPOTEZY")
    odrzucone, sprawdzone, nr = [], set(), 0
    for p1, p2 in combinations(top_ang, 2):                  # (e,t), (e,a), (e,o), ...
        for c1 in top_szyfr:
            for c2 in top_szyfr:
                if c1 == c2:
                    continue
                nr += 1
                print(f"\n[{nr}] " + opis_obliczen(p1, c1, p2, c2))
                for a, b in klucze_z_hipotezy(na_liczbe(p1), na_liczbe(c1),
                                              na_liczbe(p2), na_liczbe(c2)):
                    if (a, b) in sprawdzone:
                        print(f"  Klucz ({a}, {b}) był już sprawdzony.")
                        continue
                    sprawdzone.add((a, b))
                    if nwd(a, 26) != 1:
                        odrzucone.append((a, b, f"niedopuszczalny, NWD({a}, 26) = {nwd(a, 26)}"))
                        continue
                    jawny = SzyfrAfiniczny(a, b).deszyfruj(szyfrogram)
                    chi2 = chi_kwadrat(jawny)
                    angielski = chi2 <= PROG_CHI2_NA_LITERE * n
                    print(f"  Odszyfrowanie: {jawny[:30]}...  chi^2 = {chi2:.1f} -> "
                          f"{'TEKST ANGIELSKI' if angielski else 'nonsens'}")
                    if angielski:
                        return (a, b), jawny, chi2, odrzucone
                    odrzucone.append((a, b, f"nonsens, chi^2 = {chi2:.1f}"))
    return None, None, None, odrzucone


def main():
    if len(sys.argv) >= 5 and sys.argv[1] == "szyfruj":
        try:
            szyfr = SzyfrAfiniczny(int(sys.argv[2]), int(sys.argv[3]))
        except ValueError as blad:
            sys.exit(str(blad))
        print(szyfr.szyfruj(" ".join(sys.argv[4:])))
        return
    if len(sys.argv) < 2 or sys.argv[1] != "analizuj":
        sys.exit(__doc__)

    szyfrogram = tylko_litery(" ".join(sys.argv[2:])) if len(sys.argv) > 2 else SZYFROGRAM_Z_WYKLADU
    if not szyfrogram:
        sys.exit("Szyfrogram nie zawiera liter A-Z.")
    print(f"Przechwycony szyfrogram, długość {len(szyfrogram)} liter:\n{szyfrogram}\n")
    klucz, jawny, chi2, odrzucone = zlam_szyfrogram(szyfrogram)
    print()
    rysuj_histogram(policz_litery(szyfrogram), len(szyfrogram))

    print("\nODRZUCONE KLUCZE:")
    for a, b, powod in odrzucone:
        print(f"  ({a}, {b}) - {powod}")
    if klucz is None:
        print("\nŻaden klucz nie dał tekstu angielskiego - szyfrogram jest prawdopodobnie za krótki.")
        return

    a, b = klucz
    szyfr = SzyfrAfiniczny(a, b)
    print(f"\nWYNIK: klucz (a, b) = ({a}, {b})")
    print(f"Funkcja deszyfrująca: {szyfr.wzor_deszyfrowania()}")
    print(f"Odszyfrowany tekst: {jawny}")
    print(f"Uzasadnienie: NWD({a}, 26) = 1, chi^2 = {chi2:.1f} <= "
          f"{PROG_CHI2_NA_LITERE * len(szyfrogram):.1f} (rozkład liter zgodny z tabelą 2.1)")
    print(f"Kontrola: e(odszyfrowany tekst) daje ten sam szyfrogram -> "
          f"{'TAK' if szyfr.szyfruj(jawny) == szyfrogram else 'NIE'}")


if __name__ == "__main__":
    main()
