# LIS OpenCL / CalculiX — stan projektu i instrukcja wznowienia

**Aktualizacja: 2026-12-10, 19:59 CET.** Repozytorium: [3rav/lis](https://github.com/3rav/lis). Ten dokument jest trwałym punktem wznowienia; nie polega na pamięci konkretnego chatu. Zaktualizować po każdym istotnym commicie, przebiegu CI, walidacji sprzętowej i pomiarze. Nie oznaczać planów jako wykonanych. Zachowywać surowe dowody, sumy SHA-256, polecenia, wyniki negatywne i granice zakresu testów.

## 1. Nienaruszalne referencje

| Ref / etap | Commit / dowód |
|---|---|
| Przypięty upstream anishida/lis | `9191db1ce9bc0775963acfd06074dc3950c524ac` |
| Oryginał feature/opencl-ccx-diagnostics | `9a7ed407371df3204287774d7f928bf514aea07f` |
| Backup backup/opencl-ccx-pre-rebase-20261210 | ten sam `9a7ed407371df3204287774d7f928bf514aea07f` |
| automation/opencl-ccx-rebase-20261210 | `c0b52bcc6c5b5e31aa3646fd70df13c912f12ca8` |
| automation/opencl-ccx-cleanup-20261210 | `9dcf7f0dedda5c0000163df21cb7c6ce5a42f459` |
| Zakwalifikowany rebase przed cleanup | `6cc40e609a3b3ac441e3f0b3c3b8bfd672ee380f`, [CI 72](https://github.com/3rav/lis/actions/runs/48559730318) |
| Najnowszy zakwalifikowany kandydat (stage 5) | `e9d8665409d26b76ed78383144444caf1692089a`, [CI 78](https://github.com/3rav/lis/actions/runs/48611946740) |

Stan referencji i 17/17 zadań CI 78 sprawdzono ponownie przez GitHub 2026-12-10. Oryginału ani backupu **nie zmieniać**. Nie robić force push. Nie otwierać PR-ów do głównego repo bez zgody właściciela. Nie usuwać funkcjonalności, flag, publicznych symboli i algorytmów eksperymentalnych przed pomiarami i świadomą decyzją.

**Uwaga:** e9d86654 nie jest obecnie osiągalny jako commit przez API GitHub (422). To commit wewnątrz artefaktu Git Bundle, NIE head gałęzi automatyzacji. Wcześniejszy push odmówił uprawnień do modyfikowania workflow. Publikacja docelowej gałęzi wymaga normalnego uwierzytelnienia właściciela z uprawnieniami do workflow. Nie obchodzić ograniczeń uprawnień.

## 2. Odtworzenie dokładnego kodu

Artefakt CI 78: [opencl-rebase-evidence](https://github.com/3rav/lis/actions/runs/48611946740/artifacts/16434204695), ID 16434204695. Nazwa pobrana przez użytkownika: opencl-cleanup-e9d86654.zip (~104 MiB). Użytkownik już posiada lokalną kopię po testach Windows. Archiwum zawiera candidate.bundle, candidate-sha.txt, candidate-bundle.sha256, block-cg.patch i post-rebase.patch.

- SHA-256 ZIP: `83ffbd9702dd092f43716903308c62192f82c96893aa79df65c479a1a5ebf0d6` (konkretna pobrana kopia).
- SHA-256 candidate.bundle: `65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f`.
- Gałąź w bundle: `review/opencl-ccx-cleanup-20261210`.
- HEAD: `e9d8665409d26b76ed78383144444caf1692089a`.

W nowym środowisku pobrać artefakt lub użyć kopii właściciela. Artefakty Actions wygasają — nie traktować ich jako jedynej trwałej kopii historii.

```bash
mkdir -p lis-qualified-bundle
unzip opencl-cleanup-e9d86654.zip -d lis-qualified-bundle
cd lis-qualified-bundle
printf '%s  %s\n' 65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f candidate.bundle | sha256sum -c -
git clone --branch review/opencl-ccx-cleanup-20261210 candidate.bundle ../lis-qualified
cd ../lis-qualified
test "$(git rev-parse HEAD)" = e9d8665409d26b76ed78383144444caf1692089a
git merge-base --is-ancestor 9191db1ce9bc0775963acfd06074dc3950c524ac HEAD
git fsck --full
```

Właściciel może później opublikować tę gałąź poprzez własne uwierzytelnienie Git. Najpierw sprawdzić, czy gałąź docelowa istnieje, nie nadpisywać cudzych zmian, nie używać force. Do tego czasu przechowywać ZIP lokalnie.

## 3. Historia techniczna i CI

| Etap | Kandydat | Wynik |
|---|---|---|
| Rebase | 6cc40e60 | 215/215 operacji, [72](https://github.com/3rav/lis/actions/runs/48559730318): 10/10, 66/66 kroków eksperymentalnych |
| Cleanup 1 | 1e6dc97b | [74](https://github.com/3rav/lis/actions/runs/48565901379): 10/10 |
| Cleanup 2 | 68425212 | [75](https://github.com/3rav/lis/actions/runs/48595601894): 10/10 |
| Cleanup 3–4 | bd06a8a7 | [77](https://github.com/3rav/lis/actions/runs/48606171123): 16/16 |
| Cleanup 5 | e9d86654 | [78](https://github.com/3rav/lis/actions/runs/48611946740): 16/16 + przygotowanie PASS |

Cleanup 1: przywrócono generatory upstream Autoconf 2.72 / Automake 1.18.1, zachowano Libtool 2.4.6. Politykę adaptacyjną przeniesiono do prywatnego lis_opencl_adaptive.inc (nie duplikować cache per translation unit), jawna własność odłączonego ILU i test mock cleanup. Cleanup 2: normowe kryterium SELL dla FP64 (1e-12), FP32 (1e-5), odrzucanie zerowej/niepełnej/niefinitywnej referencji, regresja ParILU0. Cleanup 3–4: opcjonalny callback preconditionera inverse-pencil_ex, zachowane pierwotne API, test źle uwarunkowanej macierzy, jawny limit 128 MiB i dokładna symetria, trzy nowe standardowe testy Automake (ISAI LS, pencil, partition host), wyłączenie 20 historycznych plików tylko z archiwum wydania, filtry PR CCX, regeneracja Makefile.in. Cztery dokładnie wskazane końcowe spacje w wygenerowanym test/Makefile.in pozostawiono dla odtwarzalności; nie wyłączać globalnie kontroli whitespace. Cleanup 5: ponowna próba fizycznego certyfikatu Block CG w pierwotnym budżecie, po pierwszym finite miss próg 0.5*tol lub ostatni krok; publikacja tylko po oryginalnym tol. 66 ciał kroków CI przeniesiono do 8 skryptów tools/ci/opencl, zachowano niezależny stan shell, przypięto 12 workflowów akcji do SHA. Testy nadal opt-in, bez osłabiania certyfikacji i transakcyjnego fallbacku.

CI jest kwalifikacją przez staging: pobranie i zweryfikowanie bundle, uruchomienie oryginalnych shell steps z env; checkout/upload zastąpione restore/evidence. Nie utożsamiać tego z identycznym natywnym przebiegiem wszystkich workflowów. Linux/PoCL to nie fizyczne GPU. 16 pakietów obejmuje no-sdk, CPU-only, kernel-runtime, MPI, FP32, regresje FP64, experimental-native-isai, regeneration/archive oraz sześć CCX/H8/partition/parser.

## 4. Walidacja fizyczna Radeon — zakończony zakres

2026-12-10, Windows MSYS2 UCRT64, GCC 16.2.0, Make 4.4.1, Git 2.56.1, OpenCL.dll AMD. GPU 0 = RX 9060 XT gfx1200, driver 3686.0 (PAL,LC), 16 GB, OpenCL C 2.0, FP64/FP16, workgroup max 256, preferred multiple 32, local memory 32 KiB. Drugi GPU gfx1036, driver 3652.0, zintegrowany. Nie instalować PoCL ani WSL na potrzeby tej kwalifikacji.

Oryginalny runner v1: probe PASS, wszystkie 43 etapy kod 0, końcowe NOT QUALIFIED przez zbyt szeroką kontrolę tożsamości GPU. Audyt surowych logów potwierdził celowe fixture'y 0,1 wyłącznie w device-primitives FP64 (3 przypadki po 60 operacji) i FP32 primitive-scalar/group/tune (3 przypadki po 3 operacje). Nie był to fallback ani wybór złej karty w solverach. Po audycie: **43/43 PASS (38 mandatory + 5 optional), 51 nested cases, 43 top-level + 27 recycling hashes verified.** Nie powtarzać testów tylko z powodu błędu klasyfikacji. Runner v2 zawęża wyjątki do konkretnych jawnie wielourządzeniowych fixture'ów; 22 testy parsera. Nie oznaczać v2 jako ponownie uruchomionego na sprzęcie.

Surowy dowód: `radeon-ucrt64.zip` na komputerze właściciela; SHA-256 `2908b9ca0e9a4e2b5f883000fdaa1f0e0a7b80f5725299df40c087556ab70ae3`. Oryginał niezmodyfikowany. Audyt [radeon-ucrt64-audit.json](tools/rebase-review/handoff/radeon-ucrt64-audit.json) zapisany w tym Git; SHA-256 `1b26f4bd26d2e84e14ac6f38cb646adfdccb42dc14be456bc7b32268f676fa23`. Surowy ZIP zawiera lokalne ścieżki i pozostaje u właściciela; w razie potrzeby ponownie załączyć do chatu.

| Metoda | Certyfikowane | Maks. residual |
|---|---:|---:|
| SELL FP64 | 4/4 | 4.39e-13 |
| SELL FP32 | 16/16 | 2.69e-6 |
| SELL mixed | 16/16 | 1.40e-13 |
| ISAI wszystkie formaty | 144/144 | 8.58e-9 |
| ISAI refresh | 40/40 | 6.30e-9 |
| TNS | 18/18 | 8.62e-9 |
| FSAI | 6/6 | 4.27e-11 |
| Block FGMRES RHS | 6/6 | 4.12e-11 |
| Recycling TNS | 8/8 resident + 1 forced CPU fallback | 6.66e-11 |
| Recycling FSAI | 8/8 resident + 1 forced CPU fallback | 8.42e-11 |

SELL FP64 autotune C=32 sigma=1024, CG CSR 41.71 us -> SELL 22.23 us (1.88x), FGMRES 34.31 -> 22.19 us (1.55x). To czasy prób autotunera, **nie przyspieszenie całego solve względem CPU**. Adaptacyjny ParILUT we wszystkich 6 kwalifikowanych próbach wybrał dokładny ILUT, więc nie dowodzi przewagi ParILUT. Command buffer 1.0 i opcjonalne subgroups niedostępne, portable fallback PASS. Nie kwalifikowano MPI na fizycznym GPU ani ogólnej wielourządzeniowej pracy solverów (tylko fixture'y prymitywów).

## 5. Bieżące zadanie — benchmark CPU kontra RX 9060 XT

**Odebrano oba archiwa benchmarków UCRT64.** Audyt 60 próbek i 120 hashy logów: CG 36/36 PASS (27 rezydentnych GPU); FGMRES 6/24 kwalifikowanych (tylko CPU), 18 GPU odrzuconych poprawnie przez parser. Wszystkie 60 rozwiązań spełnia 1e-8. Brak przyspieszenia CG w zimnych próbach. Szczegóły w sekcji 8 i pliku [radeon-performance-audit.json](tools/rebase-review/handoff/radeon-performance-audit.json).

Pliki trwałe w tools/rebase-review/handoff/:
- benchmark-lis-radeon-ucrt64.py — SHA256 `f96ea4d1cabdd055fca08d7db7852c658a85f22428bd06e930805217a0abc5e8`.
- validate-lis-radeon-ucrt64.py — oryginalny runner v1 (dowód reprodukcji).
- validate-lis-radeon-ucrt64-v2.py — SHA256 `36418561f275dd1581623dcbc2c87071ddb8aa7806985ec707b33ebb071b5c6b`.
- radeon-ucrt64-audit.json — audyt.
- lis-opencl-upstream-5-pr-plan.md — historyczny plan 5 PR (stan opisany w nim dotyczy cleanup 1; aktualny status jest w tym dokumencie).

Użytkownik pracuje w terminalu UCRT64, katalog pobrań Windows. Po pobraniu benchmarku i ZIP do tego samego katalogu:

```bash
cd "$(cygpath -u "$USERPROFILE")/Downloads"
python3 benchmark-lis-radeon-ucrt64.py opencl-cleanup-e9d86654.zip \
  --device 0 --threads 8 --jobs 8 --repeats 3 --out radeon-performance
```

Oczekiwane archiwum: radeon-performance.zip. Poisson 3D 24^3=13824, 48^3=110592, 64^3=262144 niewiadomych, 4 konfiguracje CPU/CSR/SELL/SELL-tune, 3 powtórzenia = 36 pomiarów. Tolerancja 1e-8. Runner sprawdza fizyczny certyfikat, tożsamość gfx1200, liczbę iteracji i rzeczywiste użycie żądanej ścieżki, odrzuca fallback jako przyspieszenie. Wykonany benchmark serial FGMRES (wyniki w sekcji 9):

```bash
python3 benchmark-lis-radeon-ucrt64-v2.py opencl-cleanup-e9d86654.zip \
  --device 0 --threads 1 --jobs 8 --suite fgmres --sizes 24,48 \
  --repeats 3 --out radeon-preconditioners-serial
```

CPU ILUT kontra GPU exact ILUT, ISAI, TNS-2. Dla realnej macierzy użyć --matrix K.mtx --rhs rhs.mtx, --suite fgmres; --spd tylko gdy właściciel potwierdzi SPD. RHS MatrixMarket vector coordinate (generator/normalizer konwertuje standardową kolumnę MatrixMarket). Zachować rzeczywiste wyniki (CSV/JSON/logi), porównać mediany całego czasu rozwiązania (setup+solve), iteration, precon, wall, process, residual, liczbę iteracji, pamięć i nieudane próby. Nie porównywać czasu kernela z całym czasem CPU. Poisson to syntetyczna macierz, nie rzeczywiste MES.

## 6. Otwarte zadania, kolejność i reguły

1. **Najbliższy krok:** rzeczywiste macierze i RHS CalculiX (sekcja 12). Warm ISAI zakończony: 90/90 PASS, 60 resident GPU, 48 context hits, 24 inverse hits; cache przyspiesza warm ISAI 1.09x / 1.39x, fazę setup przy 110592 niewiadomych 7.76x. CPU exact serial ILUT nadal szybszy na obu testowanych rozmiarach. Warm CG 80^3 i 96^3 zakończony 90/90, 60 resident GPU, 24 trafienia cache; 1.55x i 2.11x warm speedup vs CPU, 1.16x i 1.70x dla sumy pięciu solve. Większe zimne CG zakończone: 24/24 numerycznie, 21/24 zgodnie z żądanym profilem, pierwsza przewaga scalar CSR GPU 1.07047x przy 884736 niewiadomych. 3/3 żądań SELL na 96^3 bezpiecznie wróciło do GPU CSR z powodu limitu pakowania 128 MiB. Serial FGMRES 24/24 PASS. Nie powtarzać wykonanych zimnych benchmarków bez powodu ani osłabiać kryteriów kwalifikacji.
2. Benchmark preconditionerów; następnie rzeczywiste macierze/RHS CalculiX (statyka/nieliniowe, częstotliwości/wyboczenie), cold/warm, reuse i próg GPU. Fizyczny K1100M nadal do sprawdzenia.
3. Audyt lis_opencl_ilu.h oraz lis_opencl_adaptive.inc: własność zasobów, cache, setup/refresh, allocation retry, stabilność, granice. Optymalizacja Block Gram dopiero po pomiarach. MPI: nie zastępować Allreduce lokalnym getenv; ewentualnie wykorzystać istniejące zbiorowe sprawdzenie opcji. Centralny parser konfiguracji, kompatybilność env. Nie usuwać funkcji.
4. Przygotować pięć zależnych PR (jeszcze nie wydzielono ani nie otwarto): (1) infrastruktura/build/runtime/SELL; (2) Block Krylov i inverse-pencil; (3) jawne preconditionery ILU/ISAI/TNS/FSAI/ParILUT/block; (4) recycling/CalculiX/MPI/partition; (5) adaptacyjne polityki i narzędzia pomiarowe. Każdy budowalny i testowany; rozdzielanie wg symboli/hunków, nie tylko plików. Historyczne raporty pozostawić w gałęzi badawczej, nie w docelowych PR. Pełny plan w pliku obok.
5. Utrwalić kwalifikowaną gałąź przez normalny push właściciela. Nie otwierać PR bez jego decyzji. Zachować stare referencje.

## 7. Jak wznowić w nowym chacie

Podaj ChatGPT link do tego pliku i polecenie: „Kontynuuj LIS OpenCL / CalculiX na moim forku 3rav/lis. Najpierw przeczytaj OPENCL-CCX-HANDOFF.md z gałęzi docs/opencl-ccx-progress, sprawdź obecny stan Git i ostatnie dowody. Nie powtarzaj wykonanych testów bez powodu. Aktualizuj ten plik po każdym etapie. Nie usuwaj funkcjonalności i nie otwieraj PR bez mojej zgody.”

Nowy chat powinien odczytać bieżący dokument przez połączony GitHub, sprawdzić SHA i bieżące CI, odebrać najnowszy wynik użytkownika i wykonać następny otwarty krok. Po każdej zmianie: dopisać datę, co zrobiono, ścieżki, dokładny commit, CI/artefakt, SHA-256 dowodów, PASS/FAIL wraz z zakresem oraz następne zadanie; commitować na docs/opencl-ccx-progress z kontrolą bieżącej wersji. Nie deklarować działania w tle ani traktować starej rozmowy jako źródła aktualnego stanu.

### Dziennik
- 2026-12-10: rebase 215/215, cleanup 1–5, CI 78 16/16, fizyczna kwalifikacja Radeon 43/43 po audycie, przygotowany benchmark wydajnościowy. Odebrano wyniki radeon-performance.zip i radeon-preconditioners.zip, audyt w sekcji 8. Ten dokument i kopie runnerów zapisano na osobnej gałęzi dokumentacyjnej, nie zmieniając gałęzi kodu.

## 8. Wyniki benchmarków i poprawka runnera (2026-12-10)

- **CG:** 36/36 PASS, w tym 27/27 resident gfx1200. Median wall [ms] (CPU 8 wątków / GPU CSR / SELL / tune): 24^3: 25 / 242 / 311 / 326; 48^3: 73 / 287 / 374 / 415; 64^3: 92 / 323 / 436 / 565. CPU szybszy od najlepszej GPU CSR odpowiednio 9.68x, 3.93x, 3.51x. Iteracje odpowiednio 64, 146, 135, identyczne we wszystkich profilach. Maks. independent residual 9.994e-9. Autotune wszystkie 9 razy wybrał vector CSR (choice=3 C=0 sigma=0), nie SELL. Nie ustalono progu opłacalności GPU.
- **FGMRES:** 6 CPU references PASS, 18 requested GPU runs bez diagnostyki GPU i certyfikatu, wszystkie residuale poprawne. W źródle e9d86654 src/matvec/lis_matvec_csr.c:648 występuje jawny guard `if (omp_get_max_threads()!=1) return 0;` z komentarzem Preserve the native serial triangular semantics. Użyto OMP_NUM_THREADS=8, stąd wyjście do CPU. Nie zmieniać guardu ani zaliczać czasów fallbacku jako GPU. CPU 8-thread ILUT median 51/193 ms (24^3/48^3). Nie porównywać różnych semantyk factor jako identycznej metody.
- Surowe archiwa są u właściciela: radeon-performance.zip SHA256 fbd4357ad29f0419444bc7d8029fa9a5a7248ed2ecf424de868a214f3ee15ba2; radeon-preconditioners.zip SHA256 c1aa545df5c5dfcbe19afbb6dcf98cbd545b9eeed525d67c32cae92126e46376. Zweryfikowano CRC, 120 hashy logów, 60 wierszy poprzez ponowne parsowanie, odtworzono wszystkie porównania identycznie. W repo zapisano audyt liczbowy bez lokalnych ścieżek z logów.
- Runner [benchmark-lis-radeon-ucrt64-v2.py](tools/rebase-review/handoff/benchmark-lis-radeon-ucrt64-v2.py) SHA256 0110b88965b3fbbb0eeac33b4c48c244ba23ffb4b0a61e5fb8e24edb46536351. Domyślne threads=1 dla FGMRES/all/auto z macierzą, 8 dla pozostałych; jawne >1 przy FGMRES odrzucane przed kompilacją. Dziewięć testów policy, dotychczasowe self-testy i py_compile PASS. Kod LIS bez zmian; v2 następnie uruchomiono na Windows: serial FGMRES 24/24 PASS, patrz sekcja 9. Polecenie w sekcji 5, --out radeon-preconditioners-serial. Dla CPU/GPU stosować w tej próbie ten sam serial ILUT, osobno zachować 8-wątkową referencję jako praktyczny baseline.
- Następne po serial ILUT: większe CG (80^3,96^3) i osobno warm/reuse oraz rzeczywiste macierze CalculiX. Nie uzasadniać wydajności na MES jedynie syntetycznym Poissonem. Profilować koszty inicjalizacji, redukcji i synchronizacji przed optymalizacją.

## 9. Poprawiony benchmark serial FGMRES — 2026-12-10

- **24/24 PASS**, 6 CPU i 18/18 rezydentnych RX 9060 XT gfx1200, brak fallbacków. OMP_NUM_THREADS=1 dla obu stron, trzy powtórzenia, FP64, tol=1e-8. Runner v2 sprawdzony fizycznie w tym zakresie. Wszystkie 48 sum kontrolnych logów zweryfikowane, 24 wiersze ponownie sparsowane, porównania identyczne z summary.json, wejścia macierzy/RHS identyczne z poprzednim benchmarkiem. Maksymalny niezależny residual 9.94290679897067e-9.
- Surowy dowód radeon-preconditioners-serial.zip (u właściciela), SHA-256 1eb681f8cb396a58b522f7f9c4418745a67f7cb579c367627677fea1235c45b2. [Audyt liczbowy serial FGMRES](tools/rebase-review/handoff/radeon-preconditioners-serial-audit.json).
- Median wall [ms] (CPU serial ILUT / GPU exact ILUT / GPU ISAI / GPU TNS-2): 24^3: 16 / 277 / 327 / 377; 48^3: 212 / 481 / 613 / 529. CPU szybszy od najlepszego GPU odpowiednio 17.31x i 2.27x. Iteracje 24^3: 17 / 17 / 38 / 26; 48^3: 32 / 32 / 93 / 55.
- Liczniki kerneli preconditionera przy 48^3: exact ILUT 18112 (283+283 poziomów x 32), ISAI 186 (2 x 93), TNS-2 330 (6 x 55). ISAI i TNS redukują liczbę launchy odpowiednio 97.4x oraz 54.9x, ale wymagają więcej iteracji i w tym zimnym benchmarku są wolniejsze od exact ILUT. Nie oznacza to, że algorytmy są zbędne. GPU precon_s=0 to sposób raportowania LIS, nie zerowy koszt setupu. Nie da się wyodrębnić kosztu synchronizacji wyłącznie z tych pomiarów.
- Następny krok: rozszerzyć CG do 512000 i 884736 niewiadomych, bez powtarzania dotychczasowych rozmiarów. Użyć już posiadanego v2 (limit side=96), osiem wątków i trzy powtórzenia. Polecenie:

```bash
python3 benchmark-lis-radeon-ucrt64-v2.py opencl-cleanup-e9d86654.zip \\
  --device 0 --threads 8 --jobs 8 --suite cg --sizes 80,96 \\
  --repeats 3 --out radeon-performance-large
```

Otrzymano i zweryfikowano radeon-performance-large.zip: patrz sekcja 10. Nadal potrzebny benchmark warm/reuse w jednym procesie, potem rzeczywiste macierze CalculiX. Pierwsza przewaga GPU w syntetycznym zimnym CG nie oznacza ogólnego progu opłacalności. Kod LIS i gałęzie kandydata bez zmian.

## 10. Większe zimne CG i pierwszy crossover GPU — 2026-12-10

- Surowe archiwum radeon-performance-large.zip SHA256 277218b85b41bc7734547575fc86ae2147c3198220847a8980a263658311eba0. [Audyt](tools/rebase-review/handoff/radeon-performance-large-audit.json). CRC, 48 hashy logów, 24 wiersze ponownie sparsowane i porównania dokładnie zgodne z summary.json. 24/24 poprawne numerycznie; 21/24 zgodnych z żądanym profilem (6 CPU i 15 GPU). Wszystkie 18 prób GPU rezydentne na gfx1200, ale 3 żądania SELL użyły CSR. Maks. independent residual 9.988265216854879e-9.
- Median wall [ms] CPU 8 wątków / GPU CSR / SELL / tune: 80^3 (512000, 3545600 nnz): 262 / 429 / 533 / 744; 96^3 (884736, 6137856 nnz): 638 / 596 / NIEKWALIFIKOWANY SELL (620 ms CSR fallback) / 825. Iteracje odpowiednio 163 i 197 dla wszystkich profili. CSR GPU 588–599 ms vs CPU 618–659 ms przy 96^3; mediana 1.07047x. Cały proces (z wejściem/końcowym niezależnym sprawdzeniem) praktycznie remis 2598.274 vs 2589.886 ms. To pierwszy obserwowany crossover tylko w tych syntetycznych warunkach, nie claim MES.
- SELL: w każdym z trzech przebiegów 96^3 log pokazuje SELL launches=0 builds=0 fallback=197 slots=0, CSR scalar=197 i prawidłowy certyfikat GPU. Źródło e9d86654 src/matvec/lis_opencl_sell.h lis_sell_pack_layout ogranicza dodatkowe pakowanie host/device do 128 MiB. Przy C=32 dolne ograniczenie 28*nnz+16*n+8*(ceil(n/32)+1) daje 177.609 MiB dla 96^3 (bez paddingu), więc limit wymusza odrzucenie jeszcze przed alokacją payload. Dla 80^3 minimum 102.612 MiB. To nie brak VRAM. Zachować guard; ewentualny opt-in budżet dopiero po osobnych testach i uzasadnieniu. Wszystkie 6 nowych i łącznie 15 prób autotune wybrały vector CSR choice=3 C=0 sigma=0; strojenie zwiększa koszt zimnego solve.
- Następne: porównać w jednym procesie CPU, GPU bez cache i GPU z cache kontekstu/programu na identycznych macierzach/RHS. Osobno pierwszy solve, warm mediana, cała sekwencja, profil discovery/context/base_program/buffers/iterations/cpu_certify. Nie mylić cache kontekstu z zachowaniem CSR lub faktoryzacji; nie zmieniać algorytmów. Runner warm przygotowany lokalnie, testy parsera 8/8 i rzeczywista sekwencja CPU 5/5 PASS; fizyczny Windows jeszcze niepotwierdzony. Instrukcja i kod zapisane poniżej. Kod LIS bez zmian.

### Runner warm/reuse — następne uruchomienie

- [benchmark-lis-radeon-warm.py](tools/rebase-review/handoff/benchmark-lis-radeon-warm.py), SHA256 39d59c9db5de67422d11cce46fad12c8482c00957d061ce9a440667282290620. Wymaga oryginalnego benchmark-lis-radeon-ucrt64-v2.py (SHA256 podany w sekcji 8) w tym samym katalogu. Używa istniejącego harnessu kandydata tools/benchmark_opencl_reuse.py, weryfikuje tożsamość gfx1200 dla każdego solve, certyfikaty, liczniki scalar CSR, cache hits, profile oraz residuale. Nie modyfikuje LIS. Testy parsera 8/8, py_compile i realny CPU CG 5/5 PASS; wykonanie na Windows/Radeon oczekuje.
- Uruchomić najpierw CG: trzy niezależne batch'e x pięć solve x trzy konfiguracje x dwa rozmiary = 90 rozwiązań. CPU i GPU z 8 wątkami; bez cache kontekstu i z cache kontekstu; identyczna macierz i RHS, zerowy start i nowy solver dla każdego solve, nie jest to recycling Krylov ani zmieniająca się macierz. Harness wykonuje konfiguracje w stałej kolejności, możliwy wpływ temperatury i driver cache. Sumy wszystkich logów w warm-summary.json.

```bash
python3 benchmark-lis-radeon-warm.py opencl-cleanup-e9d86654.zip \
  --device 0 --threads 8 --jobs 8 --suite cg --sizes 80,96 \
  --repeats 5 --batches 3 --out radeon-warm-cg
```

Odebrano i zweryfikowano radeon-warm-cg.zip (sekcja 11). Następnie uruchomić ISAI cache z --suite isai --threads 1 --sizes 24,48 --out radeon-warm-isai (analogicznie 5 powtórzeń i 3 batch'e). Warm CG już zweryfikowany; brak jeszcze pomiarów warm ISAI. Następnie rzeczywisty CalculiX.

## 11. Warm CG na RX 9060 XT — 2026-12-10

- [Audyt liczbowy warm CG](tools/rebase-review/handoff/radeon-warm-cg-audit.json). Surowy ZIP radeon-warm-cg.zip (u właściciela) SHA256 84fb98102089d8d78985124d6495c63093290067fc862addb87aa430e99d8584. CRC, komplet 55 hashy, 90 wierszy CSV/log ponownie zweryfikowanych oryginalnym parserem e9d86654, wszystkie 6 podsumowań i mediany odtworzone dokładnie. Macierze i RHS identyczne hashami z cold 80/96. 90/90 PASS, 30 CPU, 60 resident gfx1200, 24/24 trafienia cache; maks. niezależny residual 9.988265215199103e-9, iteracje 163/197 identyczne. Brak fallbacku.
- Mediany warm [ms] CPU 8 threads / GPU context off / GPU context on: 80^3: 223 / 303.5 / 143.5; 96^3: 535.5 / 464.5 / 254. GPU cache-on względem CPU 1.5540x / 2.1083x; względem GPU cache-off 2.1150x / 1.8287x. Median pierwszego solve [ms]: 217 / 442 / 402; 513 / 597 / 540. Suma pięciu solve median [s] CPU / off / on: 1.142 / 1.654 / 0.981; 2.646 / 2.451 / 1.557. Sekwencja GPU cache-on względem CPU 1.1641x / 1.6994x.
- Profile (mediany 12 warm solve w każdej konfiguracji): 96^3 base_program 55.660 ms -> 0.00250 ms, destroy 57.134 -> 4.594 ms, context_queue 18.884 -> 5.122 ms, iterations 282.650 -> 205.225 ms, CPU certify 6.631 -> 6.619 ms. Fazy mogą się nakładać (nie sumować). Każdy solve nadal raportuje CSR uploads=3. Cache kontekstu/programu, nie reuse macierzy, preconditionera ani Krylov.
- Porównanie w stałej kolejności cache-off/on/CPU, trzy niezależne batch'e, pięć solve w procesie, zero start, identyczny RHS. Sumy solve bez wczytania i końcowej niezależnej kontroli, nie całkowity czas procesu. Możliwy efekt temperatury i driver cache. Nie generalizować na MES.
- **Odebrano radeon-warm-isai.zip — wyniki w sekcji 12.** Ten sam runner warm, już wykonany w trybie CG na Windows. Tryb ISAI wymaga 1 wątku hosta, FGMRES+ILUT, dwa profile GPU z identycznym ISAI FP64 lanes=1 i aktywnym cache kontekstu, zmieniamy tylko inverse cache. CPU reference to serial exact ILUT (inny preconditioner niż ISAI, jawnie oznaczyć). Pinned tools/benchmark_opencl_reuse.py sprawdza ordered miss/build0/build1 i hit/cert/apply, realne aplikacje ISAI, 4 trafienia faktora przy 5 solve, zgodne iteracje cache-off/on. Tryb ISAI potwierdzony fizycznie w runnerze warm: 90 solve i 24 inverse hits (sekcja 12). Polecenie:

```bash
python3 benchmark-lis-radeon-warm.py opencl-cleanup-e9d86654.zip \
  --device 0 --threads 1 --jobs 8 --suite isai --sizes 24,48 \
  --repeats 5 --batches 3 --out radeon-warm-isai
```

Po audycie: pomiar na rzeczywistych macierzach/RHS CalculiX, opcjonalnie reuse przy zmiennym RHS i zmiennych współczynnikach. Kod LIS bez zmian, nie otwarto PR. Zachować wszystkie algorytmy i oryginalny bundle.

## 12. Warm ISAI na RX 9060 XT — 2026-12-10

- [Audyt warm ISAI](tools/rebase-review/handoff/radeon-warm-isai-audit.json). Surowy ZIP radeon-warm-isai.zip u właściciela, SHA256 948f23b1d2be4f4b7fdc18a22d8cb108ab9d36beb6f01fda42032543ff06580c. CRC, 55 hashy, komplet 90 rekordów z CSV, wszystkie mediany i profile sprawdzone niezależnie; 60 certyfikatów resident gfx1200, 48/48 context hits, 24/24 inverse hits. Każdy solve GPU stosuje ISAI FP64 lanes=1, zero uploadów dokładnego ILUT, 3 uploady CSR, dwa SpMV ISAI na iterację. W cache-off 30 solve buduje parę L/U; w cache-on 6 cold buduje parę L/U, pozostałe 24 trafiają w cache bez przebudowy. Łącznie 72 rekordy budowy czynników. Maks. independent residual 9.942906798551901e-9, brak fallbacków. Wejścia hashami zgodne z serial FGMRES.
- Mediany warm [ms] CPU exact serial ILUT / GPU ISAI context-on inverse-off / GPU ISAI context-on inverse-on: 24^3 (13824) 14 / 105 / 96; 48^3 (110592) 216.5 / 340.5 / 244.5. Cache-on vs off 1.094x / 1.393x. CPU exact ILUT pozostaje szybszy, na 48^3 GPU cache-on czas 1.129x CPU. Iteracje CPU/ISAI 17/38 i 32/93; cache nie zmienia iteracji ani residualu ISAI. Suma pięciu solve median [s] CPU/off/on: 0.072/0.748/0.711 oraz 1.079/1.977/1.584. W większej macierzy cache skraca sekwencję GPU o 19.9%.
- Faza gpu_precon_setup_s, mediana 12 warm solve: 24^3 16.802 -> 6.105 ms; 48^3 102.448 -> 13.195 ms (7.76x). Profil iterations_s przy 48^3 172.502 -> 164.912 ms. Nie sumować nakładających się faz. Cache przy identycznej macierzy/RHS; nie dowód dla zmieniających się współczynników lub Krylov recycling. Nie twierdzić, że FGMRES ISAI wygrywa z CPU.
- **Następny krok:** rzeczywista macierz sztywności CalculiX i odpowiadający RHS, np. K.mtx i rhs.mtx z tego samego solve. Użytkownik jeszcze nie dostarczył rzeczywistych wejść. Poprosić o pliki lub ścieżki; nie zakładać SPD, nie modyfikować ich bez zgody. Użyć już posiadanego benchmark-lis-radeon-ucrt64-v2.py, cold FGMRES/ILUT exact/ISAI/TNS przy jednym wątku; trzy powtórzenia, tol 1e-8, wynik radeon-ccx-fgmres.zip. Dla realnego układu jawnie potwierdzonego SPD osobno CG + Jacobi przy 8 wątkach (--suite cg --spd). Potem dostosować warm runner do wejść rzeczywistych i mierzyć zmienny RHS / współczynniki, rzeczywiste obciążenia CCX, nie obiecywać przyspieszenia. Zachować raw logs, certyfikację i zapisać wyniki tutaj.

```bash
python3 benchmark-lis-radeon-ucrt64-v2.py opencl-cleanup-e9d86654.zip \
  --matrix K.mtx --rhs rhs.mtx --suite fgmres \
  --device 0 --threads 1 --jobs 8 --repeats 3 --out radeon-ccx-fgmres
```

Kod LIS bez zmian; 5 PR nadal nie wydzielono. Jeśli eksportów CCX brak, najpierw ustalić wersję CalculiX, dostępny mechanizm eksportu lub model testowy. Nie zastępować rzeczywistej macierzy kolejnym Poissonem w claimach MES.

## 13. Brak wejść benchmarku CCX — 2026-12-10, 21:12 CET

Użytkownik uruchomił benchmark v2 w UCRT64 z przykładowymi nazwami K.mtx i rhs.mtx. Parser zatrzymał się przed kompilacją: "matrix file missing". To brak danych, nie regresja LIS/OpenCL. Nie powtarzać dotychczasowych benchmarków.

Sprawdzono drzewo e9d86654 oraz publiczne forki 3rav/CalculiX (main) i 3rav/CalculiX-1 (master). Dokument doc/ilutp_contact_ccx_v2_benchmarks.md opisuje prywatną serię 15 układów Newtona, 60265 DOF, ~3.62–3.65 mln wpisów; oryginalne pary A/b nie są w Git. Osobny przypadek 256_snapshot03_A.mtx / 256_snapshot03_b.mtx nie jest tym samym układem. Doc/opencl-ccx-partition-replay.md wymaga dla docelowego replay 60265 wierszy, 3629759 wpisów CSR i rzeczywistej bazy mechanicznej; nie mieszać snapshotów. Najpierw odszukać istniejące pary A/b na komputerze właściciela, nie generować zastępczego RHS. Ścieżki mogą być inne niż przykładowe.

Istniejący tools/calculix_matrixstorage_to_mtx.py w LIS konwertuje symetryczny eksport .sti/.con; nie eksportuje RHS. Sprawdzony matrixstorage.c CCX zapisuje tylko macierz, nie rzeczywisty wektor obciążenia. W sprawdzonym linstatic.c wektor b jest tworzony jako fext-f, przed solverem; gdy oryginalnych danych brak, ustalić wersję i ścieżkę używanego CCX i przygotować opt-in eksport pasującej pary przed solve (bez modyfikowania solvera, bez domyślnego zapisu prywatnych danych). Nie zakładać, że kod starego forka jest kodem zainstalowanego CCX. Na tym etapie żadnych zmian CCX ani LIS.

Następny krok: otrzymać listę plików lub ścieżki istniejącej pary A/b; w razie braku ustalić źródło CCX i model .inp. Uruchomić benchmark v2 z rzeczywistymi pełnymi ścieżkami w cudzysłowie. Nie publikować prywatnych macierzy w repozytorium. Dotychczasowy stan GPU, CI, benchmarki i plan 5 PR pozostają bez zmian.

## 14. Pierwszy rzeczywisty benchmark kontaktowy CCX na RX 9060 XT — 2026-12-10

Odnaleziono prywatny zestaw LIS Contact Snapshots v2 na Google Drive. Właściciel złożył pięć części archiwum, potwierdził SHA-256 `11926a11856529af8a41ce8408c76c6ead0a2de3ea5c49abc1ec63e71daa33e3`, rozpakował 45 plików (1746155394 B), w tym 15 par A/b. Według historycznych raportów snapshoty 1/4/6/12 mają identyczne A, różne b; 12 unikatowych A. Nie publikować prywatnych danych ani lokalnych ścieżek.

Odebrano `radeon-ccx-snapshot01.zip` (21331 B), SHA-256 `596e9874fdbd7b51b9dff14c344d53c27e5878ff8a60e31ad5c90a899c821068`. ZIP CRC OK, 24/24 hashy surowych CSV/logów, 12/12 rekordów i mediany sprawdzone niezależnie. Kandydat e9d86654, bundle hash zgodny z referencją, FP64, OMP=1, maxiter=1000, tol=1e-8, trzy próby na profil, cold. A 60265 x 60265, 3621407 nnz, SHA256 a9d66f6becbdf3dc29fc97951ba7cb64a417c0797a1ff227d22fee43e6590214 (zgodna z historycznym raportem); oryginalny b SHA256 3362b35bd1f4bffc0305ee0930c45511c38cf0f446bbe63d4e9ee7bdd0b3fd83, znormalizowany b 5301c8384d9beff2c7715bef240f1a2730d015e96cfadbf0c4f52955d6999bd1. Same dane nie były ponownie odczytywane w środowisku audytu.

**12/12 numerycznie, 9/12 kwalifikowanych, 6/9 żądań GPU resident gfx1200.** Maks. independent residual 9.040315767975552e-9. Mediany wall [s] CPU ILUT / GPU exact ILUT / ISAI rejected / GPU TNS-2: 2.510 / 7.141 / 3.336 / 3.696; iteracje 28 / 28 / 28 / 79; residual 5.8382e-9 / 5.8382e-9 / 5.8382e-9 / 9.0403e-9. Mediany process [s] 4.4735 / 9.3104 / 5.2890 / 5.6886. CPU pozostaje szybszy; TNS-2 1.932x szybciej od GPU exact ILUT. L/U 3445/3628 poziomów, max width 60/51; exact 198044 direct level launches, TNS-2 474 launches (79*6). Nie utożsamiać stosunku liczby launchy z całkowitym speedup.

ISAI 0/3 kwalifikowanych, w każdym logu `native ISAI factor upper=0 cap=12 nnz=0 visits=199999930 status=rejected`, brak resident certificate i aplikacji ISAI, wynik identyczny z CPU. Silna przesłanka wyczerpania budżetu 200 mln wizyt, potwierdzony limit w starszej gałęzi feature/opencl-ccx-diagnostics; dokładnego źródła e9d86654 nie można odczytać z API GitHub (404), trzeba sprawdzić bundle. Nie uznawać za błąd numeryczny ani za wynik GPU, nie zwiększać limitu ani osłabiać tolerancji. Następny krok: opt-in zmniejszenie cap L/U (np. 4/8), z zachowaniem certyfikacji i oryginalnych guardów, po weryfikacji nazw opcji w bundle; runner v2 filtruje odziedziczone LIS_* więc zmiany muszą być jawnie w profilu testowym. Osobno snapshoty 02/03, następnie reuse 1/4/6/12. Nie zmieniano kodu LIS/CCX, nie otwarto PR. Brak kwalifikacji pełnego kontaktu, MFAMG nadal bez fizycznego near-nullspace.

## 15. ISAI 4/8 — pierwszy kwalifikowany ISAI na macierzy kontaktowej CCX — 2026-12-10

Odebrano `radeon-ccx-isai-cap4-8.zip` (16296 B), SHA-256 `cc3bf32be9941bab6bb6037a49227b18c0de0f63909d0e2a00e447d731eaaca1`. CRC OK, 12/12 sum logów i surowych CSV, wszystkie 6 wierszy numerycznych porównane z surowymi CSV; mediany niezależnie odtworzone. Ten sam e9d86654, bundle i hashe A, oryginalnego i znormalizowanego b zgodne z sekcją 14, FP64, OMP=1, maxiter=1000, tol=1e-8, cold. Zmiana wyłącznie profilu runnera v2 w pamięci, L_CAP=4 U_CAP=8, target_pct=20, lanes=1. Bez zmian limitu pracy i kodu LIS.

**6/6 PASS, 3/3 resident gfx1200, brak fallbacków.** Wszystkie 3 logi GPU identyczne. L: cap=4, nnz=232704, visits=70598195; U: cap=8, nnz=263395, visits=132340867. Oba status=ok. Payload L=3033512 B U=3401804 B (łącznie 6.137 MiB, nie całkowity VRAM). exact_factor_uploads=0, direct_applies=0, direct_level_launches=0, 236 ISAI applications, 472 SpMV ISAI, 242 scalar matrix SpMV, 3 CSR uploads, resident FGMRES certified in 236 iterations. Maks. independent residual 9.10275882296136e-9, CPU 5.838195602853782e-9. Zmniejszenie CAP pozwoliło ukończyć budowę bez zwiększenia budżetu; przyczynę poprzedniego odrzucenia silnie wspiera licznik pracy, dokładna ścieżka w e9d86654 wymaga nadal weryfikacji bundle.

Mediany wall [s] CPU ILUT 2.49300003 / GPU ISAI 4.00800014; mediany process 4.4368038001 / 6.0051368000; iteracje 28 / 236, iteration_s 0.0719995499 / 1.875, CPU precon_s 0.381000042, GPU precon_s=0 nie oznacza zerowego setupu. GPU/CPU wall 1.6077x, speedup CPU/GPU 0.6220. Względem wcześniejszej sesji: ISAI 4/8 szybszy 1.78x od GPU exact ILUT, wolniejszy 1.084x od TNS-2; różne sesje, nie dowód przyspieszenia względem CPU. Nie zmieniać domyślnych CAP na podstawie jednej macierzy.

Następny krok: trudniejszy snapshot 02, CPU ILUT, GPU exact ILUT, GPU ISAI 4/8, GPU TNS-2, po 3 cold powtórzenia z tym samym maxiter=1000 i tol=1e-8, raportować także MAXITER, BREAKDOWN, timeout i fallback (nie liczyć do przyspieszeń). Użyć w pamięci zmienionego profilu isai runnera v2, pozostawiając pozostałe profile bez zmian. Następnie osobno snapshot 03 (historyczny BREAKDOWN), a potem 1/4/6/12 warm/reuse i blok. Nie powtarzać dotychczasowych sesji bez potrzeby, nie publikować danych, nie otwierać PR. Brak jeszcze pełnej kwalifikacji kontaktowej, fizycznych wektorów near-nullspace i pomiarów MPI na fizycznym GPU.

## 16. Snapshot 02 — trudny układ kontaktowy, 12/12 MAXITER — 2026-12-10

Odebrano `radeon-ccx-snapshot02.zip` (21067 B), SHA-256 `8e18498fee830daea2f04a42b59bf32c1e35ed9ffb56ccbd5ad784ad0002cd9f`. CRC OK, 24/24 hashy surowych CSV/logów, 12/12 wierszy numerycznych zgodnych z CSV, mediany przeliczone niezależnie. Kandydat e9d86654, bundle hash zgodny z referencją, OMP=1, FP64, maxiter=1000, tol=1e-8, trzy cold powtórzenia na profil. A 60265 x 60265, 3647039 nnz, SHA256 ce5f84a57ad405181189221c9075d68cb30fb89bf2be0b5473229c3d4f808632; b oryginalny d0e1701325a3268e82ea0f924813c0767b2bfdb702873a6b8ae139b54453836a; b znormalizowany d2178062ef06c3debcc690c4241e51c76aad61e3545e7c105670497a56b0fb66. Nie odczytywano ponownie prywatnych macierzy w środowisku audytu.

**0/12 PASS, 12/12 LIS_MAXITER (status=4, exit=1, raportowane iteracje=1001), 9/9 prób GPU odrzuconych i ponowionych na CPU.** Wszystkie końcowe residuale niezależne identyczne 2.824216969832514e-5 (2824.2 razy powyżej tol), raportowane 2.824216969832435e-5. To wynik końcowej ścieżki CPU, nie residual odrzuconej próby GPU. Nie ma certyfikatu resident ani dowodu konkretnego powodu odrzucenia GPU poza komunikatem `FGMRES trial rejected; retrying on CPU (GPU budget=1000)`. Brak osobnego końcowego residualu/statusu/iteracji dla odrzuconej próby GPU; exact ILUT nie raportuje liczników aplikacji w ścieżce odrzucenia. Nie kwalifikować żadnego speedup ani wnioskować o równoważności trajektorii GPU/CPU. Nie stwierdzono regresji względem upstream bez porównania na tym samym wejściu i opcjach.

Mediany wall [s] CPU / GPU exact+CPU / GPU ISAI+CPU / GPU TNS+CPU: 18.5080001 / 224.249 / 23.552 / 32.4580002. Mediany process [s] 20.5308731 / 226.2757787 / 25.5133228 / 34.4644391. Różnica wall względem CPU 205.741 / 5.044 / 13.950 s (przybliżony dodatkowy koszt, nie izolowany czas GPU). Exact L/U levels=3888/5223, max widths=34/42. TNS degree=2 1000 applications, 6000 launches. ISAI L cap4 nnz=232586 visits=72322875, U cap8 nnz=263514 visits=141599429, status=ok oba, storage FP64 lanes=1, payload L/U=3032096/3403232, exact_factor_uploads=0, 1000 applications i 2000 SpMV. ISAI 4/8 buduje oba czynniki także na trudnym snapshotcie, ale nie daje certyfikowanego solve. Wszystkie logi stderr w ramach profilu identyczne; to powtarzalne niepowodzenie, nie timeout. Historyczne trudności ILUT nie dowodzą regresji.

Następne: snapshot 03, na razie jedno powtórzenie czterech profili (CPU/ exact / ISAI 4/8 / TNS-2), maxiter=1000 i tol=1e-8 bez zmian; jeśli pojawi się certyfikowane rozwiązanie, powtórzyć kwalifikowane konfiguracje w pełnym benchmarku. Nie powtarzać już trzykrotnie potwierdzonego snapshotu 02 bez zmiany hipotezy. Potem na 02 osobny CPU-only test z mocniejszym ILUT/ILUTP oraz kontrolą restartu i porównanie upstream przy identycznych ustawieniach; najpierw sprawdzić dostępne opcje w dokładnym bundle. Diagnostyka przyszła: przed fallbackiem raportować powód odrzucenia, status GPU, liczbę iteracji i fizyczne residuum kandydata, rozdzielić czas próby GPU i ponowienia CPU; zachować transakcyjność i certyfikację. Rozważyć ograniczony budżet próby GPU osobno od budżetu CPU, nie zmieniać domyślnych ustawień bez dowodów. Następnie warm/reuse 1/4/6/12. Kod LIS/CCX bez zmian, żadnego PR.

## 17. Snapshot 03 — BREAKDOWN i odrzucenie górnego czynnika ISAI — 2026-12-10

Odebrano `radeon-ccx-snapshot03.zip` (14630 B), SHA-256 `f42adcf4ea5d34dee048cce1f984d7862b218ea89fcc12e71cff903cf7a1eb37`. CRC OK, 8/8 hashy surowych CSV/logów, wszystkie 4 rekordy porównane z surowymi CSV, w tym status, iteracje, residuale, czasy i żądany profil. Kandydat e9d86654, bundle hash zgodny z referencją, OMP=1, FP64, maxiter=1000, tol=1e-8, jedno cold powtórzenie na profil. A 60265 x 60265, 3639839 nnz, SHA256 95f726189a36dc196400d979ce9971ce42c677727f35448372a17181c0b38d18; oryginalny b de0e84233708e1d81c72b320450d0b7349cd4a8e4bccbc73cd85ebeb64890a97; znormalizowany b 8eac70820d791432c5152299404328995d25e88016e8cc80b8768fbaa84219b3. Nie odczytywano prywatnych macierzy w środowisku audytu.

**0/4 PASS, 4/4 BREAKDOWN (status=2, exit=1, raportowane iteracje=2), oba końcowe residuale=1.** Żadnego resident certificate. Wall [s] CPU / exact GPU+CPU / ISAI rejected / TNS GPU+CPU: 7.83699989 / 181.865 / 9.10400009 / 26.631; process [s] 9.9348 / 183.9247 / 11.0978 / 28.6443. Exact i TNS na gfx1200 jawnie `FGMRES trial rejected; retrying on CPU (GPU budget=1000)`; TNS degree2 1000 applications, 6000 launches; brak liczników aplikacji exact i osobnego statusu/residualu odrzuconych prób GPU. L/U levels=4490/3426, max widths=468/10780. Exact+CPU 23.206x droższy od CPU (koszt nieudanego solve, NIE speedup). Końcowy BREAKDOWN dotyczy ścieżki końcowej, nie dowodzi BREAKDOWN prób GPU. Historyczny problem CPU potwierdzony jakościowo, bez identycznego baseline upstream.

ISAI L cap4 nnz=237488 visits=100348181 status=ok; U cap8 nnz=0 visits=199999792 status=rejected. Brak aplikacji i certyfikatu, brak jawnego komunikatu retry w tym logu. Silna przesłanka wyczerpania budżetu 200 mln dla U. 4/8 nie jest uniwersalne; nie zwiększać limitu. Naturalny fixture do fault-injection/cleanup częściowo zbudowanego L, odrzucenia U, kontroli zasobów OpenCL i niepublikowania niekompletnego cache. Sam log nie dowodzi wycieku.

Następny krok: CPU-only ILUTP na 02/03 po jednym powtórzeniu, bez zmiany tol ani maxiter; profil `LIS_OPENCL_BENCH_ILUTP_PROFILE=1` i restart 40 (domyślny restart w starszym harnessie; sprawdzić w dokładnym bundle). W starszej gałęzi feature/opencl-ccx-diagnostics test/bench_opencl_native.c profil obejmuje -ilutp 1 -ilutp_threshold 0.5 -ilut_equil 1 -ilut_rcm 1 -ilut_drop 0.005 -ilut_rate 8; to pakiet zmian, nie izolowany test pivotingu. Wymaga potwierdzenia komunikatu native ILUTP CPU profile z rzeczywistego e9d86654; runner v2 usuwa odziedziczone LIS_* więc opcje wstrzyknąć do CPU profilu w pamięci. Przy niepowodzeniu osobno restart, analiza diagonal/pivotów, ewentualny direct solver i porównanie upstream. Nie powtarzać drogich GPU prób 02/03 bez nowej hipotezy. Potem reuse 1/4/6/12. Kod LIS/CCX bez zmian, nie otwarto PR.

## 18. CPU ILUTP na snapshotach 02/03 — poprawa residualu i lokalizacja pivotu — 2026-12-10

Odebrano dwa archiwa: radeon-ccx-ilutp-02.zip (11886 B), SHA256 0de5a2a6f4a72797abfae917c38e8c25e288c32a2207a20344a9c20b45d584e5; radeon-ccx-ilutp-03.zip (11956 B), SHA256 fcb79393dba12f6bee78f38fdd921eae93c75fd21945042f4305294ec177df2d. CRC obu OK, 4/4 hashy CSV/logów zgodne, 2/2 rekordów status/iteracje/residual/czasy zgodne z surowym CSV; identyczne hashe A/b z sekcjami 16/17, kandydat e9d86654, OMP=1, OpenCL=0, FP64, restart 40, maxiter 1000, tol 1e-8, po jednej próbie. Log potwierdza native ILUTP CPU profile threshold=0.5 equil=1 rcm=1 drop=0.005 rate=8 composite=0. Zmiana pakietu parametrów, nie izolowany efekt pivotingu.

02: MAXITER status=4, exit=1, raportowane 1001 iteracji, residual raportowany 3.1409383079216003e-7, niezależny 3.140938307921719e-7; wall 21.8070002 s, iteration 17.622 s, process 23.83120399992913 s. Wobec ILUT 2.824216969832514e-5 i mediany 18.508 s: 89.916x mniejsze końcowe residuale, nadal 31.409x powyżej tol. Brak PASS. Następny kontrolowany test: ten sam profil ILUTP z restart=128 i maxiter=1000 (bez zmiany tol), jedno powtórzenie.

03: BREAKDOWN status=2, exit=1, 0 iteracji, residual raportowany 0 (nie jest dowodem zbieżności), niezależny 1; wall 15.0810001 s, process 17.112024399917573 s. Surowe stdout: lis_precon_ilutp.inc(603): lis_precon_create_ilutp_csr: ILUTP found no usable pivot at local factor row 59833 (0-based); consider fill/drop and explicit pivot regularization. To niepowodzenie setupu przed iteracjami, nie indeks oryginalnego DOF. Starsza gałąź feature/opencl-ccx-diagnostics w src/precon/lis_precon_ilutp.inc:593-605 pokazuje guard pivot==0, nonfinite pivot lub reciprocal oraz opcjonalne regularize przed guardem; nie można przesądzić który warunek zaszedł w dokładnym kandydacie. Nie dowodzi osobliwości A. Pełne źródło e9d86654 nadal w bundle; potrzebne fragmenty dokładnego kodu pivotingu, regularizacji i harnessu, zanim zmieni się profil 03. Nie zmieniać oryginalnej A/b ani tolerancji, nie oznaczać precon_s=0 jako braku kosztu setupu. Nie powtarzać drogich GPU prób ani nie zwiększać limitu ISAI. Kod LIS/CCX bez zmian; brak PR.

## 19. Snapshot 02 — CPU ILUTP restart 128, pierwsza zbieżność — 2026-12-10

Odebrano radeon-ccx-ilutp-02-r128.zip (11915 B), SHA256 718fbbee56f515f49916af2d9c647f996d81c70da03c85a04712bb048cfcad2e. CRC OK, 2/2 sumy kontrolne stdout/stderr zgodne, rekord samples.csv zgodny z surowym CSV dla rozmiaru, nnz, statusu, iteracji, residuali i czasów. Kandydat e9d86654, bundle hash zgodny z referencją, identyczne hashe A, oryginalnego i znormalizowanego b jak w sekcjach 16/18. OMP=1, OpenCL=0, FP64, maxiter=1000, tol=1e-8, jeden cold przebieg. Profil zadeklarowany w summary: LIS_OPENCL_BENCH_ILUTP_PROFILE=1, LIS_OPENCL_BENCH_RESTART=128. Log potwierdza native ILUTP CPU profile threshold=0.5 equil=1 rcm=1 drop=0.005 rate=8 composite=0; nie drukuje osobno efektywnego restartu, jego interpretację przez harness należy potwierdzić w dokładnym bundle.

**1/1 PASS, status=0, exit=0, 116 iteracji, residual raportowany 8.143059551083078e-9, niezależny 8.143059551083448e-9.** Wall 6.37300014 s, lis_s 2.30699992 s, iteration_s 0.601998568 s, precon_s 1.70500135 s, process_s 8.42827650019899 s. Wobec ILUTP R40 (MAXITER 1001, 3.140938307921719e-7, 21.8070002 s) końcowy residual 38.572x mniejszy, czas próby 3.422x krótszy. Wobec ILUT R40 residual 3468.25x mniejszy. Nie traktować porównania nieudanej i udanej próby jako speedup równoważnych rozwiązań. Brak dowodu powtarzalności i brak kwalifikacji GPU dla ILUTP R128. Jeden sukces na trudnym układzie, nie pełna kwalifikacja CCX. Nie zmieniano kodu, macierzy ani tolerancji.

Następne: potrzebny dokładny opencl-cleanup-e9d86654.zip do audytu ILUTP (snapshot 03), obsługi restartu, ISAI partial cleanup/cache i diagnostyki fallbacku. Możliwa osobna kontrola CPU ILUT bez ILUTP przy R128, aby oddzielić wpływ restartu i profilu, a następnie powtarzalność CPU ILUTP R128 oraz GPU ISAI z tym samym profilem po sprawdzeniu zgodności harnessu i certyfikacji. Nie powtarzać drogich nieudanych exact GPU prób. Danych A/b nie publikować; brak fizycznych wektorów near-nullspace nadal ogranicza ocenę MFAMG. Żadnego PR.

## 20. Odzyskano dokładne źródło e9d86654; pierwszy etap audytu — 2026-12-10

Pobrano z GitHub Actions artefakt 16434204695 z CI 78. ZIP SHA256 83ffbd9702dd092f43716903308c62192f82c96893aa79df65c479a1a5ebf0d6, candidate.bundle SHA256 65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f, oba zgodne. Klon branch review/opencl-ccx-cleanup-20261210, HEAD e9d8665409d26b76ed78383144444caf1692089a, upstream 9191db1c i rebase 6cc40e60 są przodkami, git fsck --full --no-dangling PASS. Diff upstream...e9d86654 115 plików +24592/-416, upstream...6cc40e60 128 plików +29734/-6144. Odtworzono dokładne źródło, nie trzeba ponownie przesyłać ZIP w tym etapie.

Ustalenia (linie odnoszą się do e9d86654, pliki w bundle):
1. P1 numeryczny (odziedziczony upstream): src/precon/lis_precon.c:833–860, regularize_ilu_pivot mnoży pivot przez limit/mag; dla mag subnormal iloraz może overflow mimo reprezentowalnego wyniku. Wyodrębniono dokładną funkcję, typedef double dla LIS_REAL/SCALAR, GCC -O2 test nextafter(0,1), row_scale=1, tol=1e-9, oba znaki -> +/-Inf zamiast +/-1e-9. SHA256 pliku 6d6c20df506888ce5af2431a78a911d5653bbc6804650744e7c01848c2e17055 identyczne z upstream. Rozważyć stabilną regularizację (real i complex osobno), testy subnormal/zero/znak/overflow; nie przypisywać tej przyczyny snapshotowi 03, bo jego profil nie włączał pivot_tol (domyślnie 0, lis_solver.c:409).
2. Diagnostyka odziedziczona: lis_solver.c:355 inicjalizuje resid=0, 3692–3703 przy błędzie precon_create aktualizuje retcode, nie resid. Wyjaśnia zero w snapshot 03 mimo niezależnego residualu 1, możliwość starego residualu przy reuse; nie jest fałszywym PASS w harnessie. Zbadać kontrakt API, testy przed zmianą.
3. Potwierdzono profil ILUTP i R128: test/bench_opencl_native.c:162–169,311–313,336–342; dozwolone CPU lub opt-in FP64 native ISAI:191–202. src/precon/lis_precon_ilutp.inc:592–609 guard odrzuca zero, nonfinite pivot albo niefinite reciprocal, nie rozróżnia przyczyny. Brak dowodu osobliwości A.
4. Budżet GPU: src/matvec/lis_matvec_opencl.h:35–57 domyślnie 256, policy=0 pełny native maxiter. Runner v2 jawnie wymuszał 0; koszt 181–224 s nie jest dowodem regresji przy domyślnej polityce. Istnieje LIS_OPENCL_TRIAL_MAX_SECONDS. Istnieje także opt-in LIS_OPENCL_GMRES_TRACE (gmres.h:688–689,854,1046,1108), LIS_OPENCL_PROFILE (state.h:119–126). Trace podaje GPU residual na restartach i iteracje exit, ale nie rozróżnia wszystkich przyczyn odrzucenia ani zawsze niezależnego CPU residualu GPU kandydata. Następna diagnostyka włączyć te opcje per profil (runner czyści env) i jawny cap 256.
5. ISAI: dokładnie limit 200 mln na czynnik, ilu.h:192–207. Ścieżka snapshotu 03: 1408–1432 -> lis_opencl_ilu_destroy; setup_packed:1478,1542–1545 także cleanup, caller CSR:676–680 destroy state; context.h:223–230 release wszystkich 6 CSR, tmp, scale, kernel, memset. Cache publish:363–385 tylko po finished, accepted, ready, enabled, applies, exact key; niepełna para niepublikowana. Statycznie brak dowodu wycieku na tej ścieżce; dodać mock fault injection na każdym create/upload oraz L ok/U fail w pętli w jednym procesie. Wariant LS 1381–1382 zwraca wcześniej, wymaga testu wszystkich callerów. Nie podnosić limitu ani nie włączać uniwersalnego CAP na podstawie jednej macierzy.
6. FGMRES: gmres.h:1041–1048 fizyczny residual GPU co restart, 1054–1067 niezależna weryfikacja CPU, 1088–1091 publikacja x wyłącznie po certyfikacie, 1110–1129 cleanup. P2 zwykłe GMRES bez recycling bld=0 nie stosuje workspace gate z 751 (gate z 643–652 tylko dla k>0), alokuje 2m+1 wektorów na device (813–820). R128 dla 60265 DOF to ~118.2 MiB samego V/Z, bez CSR i precon; skrajnie duże wejście wymaga wcześniejszego budżetu zasobów zamiast późnej alokacji, zachować fallback i nie zmieniać tolerancji.
7. MPI CSR:1224–1234 i 1297–1304 uzgadnia globalne minimum budżetu i konfigurację, MPI halo overlap (mpi.h:105–118,163–172) uzgadnia opt-in, kończy request również przy lokalnym błędzie OpenCL. Nie zastępować vote lokalnym getenv; odrębne testy asymetrycznych błędów, rank bez GPU, heterogenicznego budżetu, fizycznego MPI. MPI errors same w sobie wg kontraktu MPI error handler; brak dowodu deadlocku przy lokalnym błędzie OpenCL w przejrzanym fragmencie.
8. Cache/context.h:21–27,59–76,123–146 wyłączne przenoszenie własności idle pod atomic try-lock, kolejki i kernele niecache'owane; testy TSAN na różnych solverach i fault injection, nie gwarantować thread safety współdzielonego solvera ani równoczesnej modyfikacji zmiennych środowiska. Destroy:464–526 wiele clRelease* ignoruje status; oddzielnie zweryfikować politykę cache przy błędach release. FSAI adaptive gate: adaptive.inc:351–369 ograniczony do ścisłej dominacji dodatniej i symetrii, n<=8192, nnz<=262144. Adaptive multi:513–520,557–560 n<=8192, row<=33 i depth<=512; nie jest ścieżką kwalifikowaną na obecnych kontaktowych macierzach. ParILUT/TNS pilot:157–185 sprzątanie alternatywy, jakość 1897–1914 w ilu.h nie dowodzi pełnej zbieżności. SELL: sell.h:28–90 limit 128 MiB/padding 50%, nie zwiększać bez pomiarów. Block FGMRES CSR:1745–1760 limit 256 MiB szacunku, single rank, 1810–1911 wszystkie RHS certyfikowane przed publikacją, rank-deficiency i mixed convergence odrzucane na CPU. Testować duplicate RHS, prawie zależne, jeden już zbieżny, allocation failure. MFAMG composite CSR:682–705 i gmres.h:867–874 wymaga device coarse solve i rzeczywistego ISAI; korekcja multiplicative. Fizyczna baza nadal niedostępna.
9. Następny benchmark tylko snapshot 02, CPU ILUT R128 jako kontrola restartu (osobny run) i CPU ILUTP R128 vs GPU ILUTP+ISAI 4/8 R128 z limitem GPU 256, trace/profile, po 1 próbie. Certyfikacja i tol 1e-8 bez zmian; ewentualny fallback nie jest GPU PASS. Nie powtarzać drogich exact GPU prób. Snapshot 03 następnie opt-in regularizacja po przetestowaniu helpera i z dokładnym harness profile, nie modyfikować A/b.

To etap statyczny i izolowany test helpera, NIE zakończony audyt 115 plików ani nowy runtime OpenCL. Brak fizycznego GPU/ICD w środowisku audytu, brak macierzy wejściowych w tym środowisku; nie uruchomiono pełnej kwalifikacji. Kod LIS/CCX, tolerancje i gałęzie kandydata bez zmian, brak PR.

## 21. Snapshot 02 ILUTP+ISAI R128 z ograniczonym budżetem i lokalna poprawka pivotu — 2026-12-10

Odebrano radeon-ccx-ilutp-isai-02-r128.zip (13515 B), SHA256 a4cbdf5f0efe53677838348473c5b87957b8fcede88b3655028325c9f8ccd903. CRC OK, 4/4 hashy logów, 2/2 rekordów zgodnych z surowym CSV; identyczne A, oryginalny i znormalizowany b jak w sekcjach 16/18/19; commit e9d86654, bundle hash zgodny, FP64, OMP=1, maxiter=1000, tol=1e-8, po jednej próbie. CPU i GPU żądają profilu ILUTP R128, GPU jawnie cap4/8, TRIAL_MAXITER=256, GMRES_TRACE=1, PROFILE=1 (bazowe settings zawierają 0, nadpisanie profilu potwierdzone logiem budget=256). **2/2 końcowe wyniki numerycznie PASS, 1/2 kwalifikowanych, 0/1 resident GPU.** CPU ponownie 116 iteracji, residual 8.143059551083448e-9, wall 6.4059999 s; poprzedni CPU 6.37300014 s i identyczny residual. Próba GPU+CPU wall 9.58699989 s, +3.18099999 s / 49.66%; końcowe iteracje i oba residuale identyczne z CPU. Brak speedup. GPU device gfx1200 AMD 3686.0; L cap4 nnz=153120 visits=74903626, U cap8 nnz=283580 visits=198964135 (99.4821% limitu), oba status=ok, FP64 lanes1, exact_factor_uploads=0. GPU trace initial 1.0000000000000087, restart128 0.20591125210604291, restart256 0.11817295933027698, exit iter=256 budget=256 accepted=0. 256 ISAI applications, 512 SpMV, brak niezależnego CPU certyfikatu odrzuconego kandydata. GPU profile rejected total=3.2695454 s, gpu_precon_setup=1.1293659 s, iterations=2.0618939 s, context_queue=0.1224309 s, destroy=0.0571465 s, cpu_certify=0. Fazy mogą się nakładać. Limit działa, ISAI nie zachowuje jakości ILUTP dla tego układu, nie zwiększać budżetu iteracji ani budowy na podstawie tych danych.

Lokalna propozycja poprawki odziedziczonego helpera lis_precon_regularize_ilu_pivot w osobnym worktree e9d86654: real bezpośrednio przypisuje +/-limit, complex normalizuje kierunek przez największą składową i normę znormalizowanego wektora, unika overflow ilorazu limit/mag. Zero nadal +limit, tol<=0 bez zmian, guardy callerów zachowane. Dodano regresję do istniejącego test/testilupivot.c (subnormal +/-tiny, zero, tol=0, duży pivot, faza zespolona). Patch lis-pivot-regularization-e9d86654.patch SHA256 3400bb8180e90c909705d9c297823f7a7148da381fcae51dd875e925670c3a48, 2 pliki +53/-1. git diff --check i git apply --check na czystym e9d86654 PASS. Izolowany dokładny helper + test: GCC -std=c11 -O2 -Wall -Wextra -Werror, double/long double/__float128, real/complex, 6/6 RED przed i 6/6 GREEN po. Pierwszy próbny harness miał unused static helper w real, poprawiono tylko harness. Pełny build CPU real double OpenMP, static, bez MPI/Fortran/SAAMG/OpenCL, -O3, GCC 14: configure po usunięciu odziedziczonego TARGET, make -C src zakończony, testilupivot i testilutp przy OMP_NUM_THREADS=1 i 4 (OMP_DYNAMIC=FALSE) 4/4 PASS. Nie wykonano pełnych buildów complex/quad, CI, MPI, OpenCL ani nowej walidacji fizycznej. Nie dowodzi to rozwiązania snapshotu 03 (profil nie włączał pivot_tol). Nie zmieniano domyślnej tolerancji, oryginalnego bundle ani kodu na GitHub; patch lokalny jako propozycja, nie commit kandydata i nie PR. Następne: kontrola CPU ILUT R128 bez ILUTP na 02, potem odrębny opt-in eksperyment regularizacji pivotów na 03 z jawnie udokumentowaną zmianą harnessu i certyfikacją na oryginalnym A/b. Nie powtarzać nieudanej GPU ISAI 02 4/8 bez nowej hipotezy. Brak pełnego audytu i kwalifikacji kontaktowej.

## 22. Kontrola CPU ILUT R128 na 02 i przygotowanie eksperymentu pivotu 03 — 2026-12-10

Odebrano radeon-ccx-ilut-02-r128.zip (11788 B), SHA256 2d3ae42c414ad659f59929e5d89fa6b448726a516406508ee5012acaabf0355a. CRC OK, 2/2 hashy stdout/stderr zgodne, rekord samples.csv zgodny z surowym CSV; identyczne hashe A, b oryginalnego i znormalizowanego jak w 16/18/19/21. Kandydat e9d86654, OMP=1, FP64, OpenCL=0, restart=128 wg profilu i potwierdzonego wcześniej kodu harnessu, maxiter=1000, tol=1e-8. **MAXITER (status=4, exit=1), raportowane iteracje 1001, niezależny residual 1.281065105037371e-6, raportowany 1.2810651050373413e-6**, wall 21.3199999 s, iteration_s=19.102 s, precon_s=0 (nie oznacza braku setupu), process_s=23.3192014999222 s. Wobec zwykłego ILUT R40 residual 22.0459x mniejszy, ale nadal 128.1065x nad tol. W układzie 2x2 (ILUT/ILUTP x R40/R128) tylko pełny profil ILUTP R128 daje PASS (116 iteracji, residual 8.14306e-9, powtórzony dwukrotnie). Wpływ pivotingu nierozdzielony od equil, RCM, fill/drop. Nie powtarzać nieudanej próby bez zmiany hipotezy.

Przygotowano lokalny companion benchmark-lis-ccx-pivot03.py SHA256 ca65ee078cb9e3c8e7d1b2486660a79174f8aac3c480a711e3f8cd803d6c6a8c. Używa istniejącego runnera v2 (sprawdzony SHA256 źródła z docs branch 0110b88965b3fbbb0eeac33b4c48c244ba23ffb4b0a61e5fb8e24edb46536351; oba unikatowe anchory potwierdzone), oryginalnego bundle, kontroluje hashe A/b snapshot 03 i znormalizowanego b. W tymczasowym klonie po fsck stosuje sprawdzony patch helpera z sekcji 21, zmienia tylko harness (oryginalny SHA256 2da91c79576b2ff15cfc9ed4c58947a887074b7daf6ad256a42f4e35d3ea37af, zmodyfikowany 6683b09c89d80072cf7e5ec24f0585f973817c161753291d85cf96bb39721b64). Profil CPU ILUTP threshold=.5 equil=1 rcm=1 drop=.005 rate=8 + jawne -ilu_pivot_tol 1e-9 + R128, maxiter=1000, OMP=1, tol=1e-8, jedno powtórzenie. Harness sprawdza efektywne opcje przed solve i raportuje je w stderr, runner wymaga tego dowodu dodatkowo do dotychczasowych kryteriów. Archiwum zawiera patch, diff harnessu, hash i flagę zmodyfikowanego working tree; base commit nie jest nowym niezmodyfikowanym kandydatem. Regularizacja dotyczy preconditionera, nie zmienia oryginalnego A/b ani tolerancji rozwiązania. Restart 128 wybrany na podstawie 02; zmiana helpera + regularizacji + restartu względem 03 R40 to eksperyment diagnostyczny, nie izolowany test pojedynczej przyczyny.

Lokalnie Python compile PASS, dokładny harness zmodyfikowany zgodnie z oczekiwanym hashem, skompilowany z wcześniej zbudowaną CPU/OpenMP biblioteką po patchu. Smoke test testmat0.mtx (100x100,460 nnz), synthetic known RHS, OMP=1, CPU ILUTP, efektywny restart=128, ilu_pivot_tol=1.0000000000000001e-09, status=0, 5 iteracji, niezależny residual 2.0020314376008207e-9. Nie uruchomiono pełnego wrappera na Windows ani snapshotu 03, nie wykonano nowego CI. Oczekiwany raport radeon-ccx-ilutp-03-pivot1e9-r128.zip; przy niepowodzeniu ocenić setup i residual, nie podnosić tolerancji. Oryginalny ZIP, runner v2 i kod GitHub LIS/CCX pozostają bez zmian, brak PR.

## 23. Snapshot 03 po regularizacji — setup ukończony, BREAKDOWN FGMRES — 2026-12-11

Odebrano radeon-ccx-ilutp-03-pivot1e9-r128.zip (14775 B), SHA256 c1bc837b5e359a2e7c064aa16b38e8802b5a25bd3fe5f2c594b34ea063c31647. CRC OK, 4/4 hashy (stdout, stderr, patch helpera i diff harnessu) zgodne. A i oryginalny/znormalizowany b zgodne z sekcjami 17/18. Baza e9d86654, working tree modified=true, helper patch SHA256 3400bb8180e90c909705d9c297823f7a7148da381fcae51dd875e925670c3a48. Log jawnie potwierdza ILUTP threshold=.5 equil=1 rcm=1 drop=.005 rate=8, restart=128 i ilu_pivot_tol=1.0000000000000001e-09. CPU FP64, OMP=1, maxiter=1000, tol=1e-8. Wynik status=2 BREAKDOWN, exit=1, 2 iteracje, oba residuale=1, wall=15.1259999 s, process=17.2591692 s, lis_s=.0659999847, iteration_s=.0220000744, precon_s=.0439999104 (nie pełny koszt setupu). W odróżnieniu od poprzedniego ILUTP bez regularizacji (0 iteracji, brak pivotu 59833), faktoryzacja została ukończona, FGMRES rozpoczął iteracje. Nie przypisywać tej zmiany wyłącznie poprawce helpera; jednocześnie włączono regularizację i restart128. Brak dowodu rozwiązania układu ani jego osobliwości.

Ponownie odtworzono dokładny bundle (SHA256 65b1f48b5553088b06059dcbc4ef2ea7a90f12c4ebd115a414601edc48bfd79f, HEAD e9d86654). Statyczna obserwacja: src/vector/lis_vector_ops.c:210–265 norm2 sumuje kwadraty i może overflow dla skończonych danych; src/solver/lis_solver_gmres.c:1699–1729 Arnoldi nrm2 oraz Givens rr=sqrt(aa*aa+bb*bb), guard sprawdza zero i NaN, nie Inf. To ryzyko numeryczne, nie udowodniona przyczyna 03. Nie zwiększać na ślepo pivot_tol. Przygotowano lokalny companion benchmark-lis-ccx-trace03.py (SHA256 015327ef9b8f58a2ca3c45360bb468c0a6f5dfad3bb5ae9f0653c4bc88ba116f), wymaga poprzedniego benchmark-lis-ccx-pivot03.py o przypiętym SHA. W tymczasowym klonie zachowuje eksperyment 1e-9 R128, dodaje tylko diagnostykę w lis_solver_gmres.c i lis_precon_ilutp.inc: liczba regularizowanych pivotów, pierwszy/ostatni wiersz, swaps, min pivot, max inverse/L/U, nnz i nonfinite; pierwsze trzy iteracje v wejściowe, M^-1 v, A z, po ortogonalizacji, maxabs, stabilna norma hypot skończonych składowych, liczba/indeks nonfinite, norma Arnoldiego i Givens aa/bb/rr/hypot, gałąź BREAKDOWN lub callback_failure. Zapisuje diffy i hashe, nie zmienia arytmetyki eksperymentu, tolerancji, A/b. Czasy instrumentowane nieporównywalne z benchmarkiem. Python compile, anchory i hashe, git diff --check, build CPU/OpenMP oraz smoke test 100x100 testmat0.mtx PASS (5 iteracji, niezależny residual 2.0020314376008207e-9, zgodny z sekcją 22, logi statystyk obecne). Nie uruchomiono całego wrappera na Windows ani trace na prywatnej macierzy. Następny wynik radeon-ccx-ilutp-03-trace.zip. Na podstawie trace rozróżnić wzrost w preconditionerze, overflow norm/Givens lub inną przyczynę; dopiero potem rozważać regularizację, fill/drop lub poprawkę stabilnej normy. W razie potrzeby niezależna referencja direct solver z limitem pamięci. Kod LIS/CCX na GitHub i oryginalny bundle bez zmian, brak PR, pełny audyt nadal otwarty.
