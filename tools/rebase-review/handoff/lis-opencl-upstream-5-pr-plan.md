# LIS OpenCL / CalculiX — plan pięciu PR-ów do upstreamu

**Baza upstream:** `9191db1ce9bc0775963acfd06074dc3950c524ac`  
**Nienaruszalna referencja:** `6cc40e609a3b3ac441e3f0b3c3b8bfd672ee380f`, CI [72](https://github.com/3rav/lis/actions/runs/48559730318), 10/10 pakietów, 66/66 kroków eksperymentalnych.  
**Pierwszy etap porządkowania:** `1e6dc97be0696c5a07c489ec1f83dccd3ba615ba`, [CI 74](https://github.com/3rav/lis/actions/runs/48565901379). Nowa kwalifikacja w toku w chwili przygotowania planu; nie zastępuje referencji przed pełnym PASS.  
**Zasada:** pięć zależnych, przeglądalnych PR-ów. Nie otwierać ich przed przejściem wszystkich bramek. Nie usuwać solverów, operatorów, trybów, zmiennych konfiguracyjnych ani symboli. Żadna funkcja nie przechodzi automatycznie do ustawień domyślnych.

## Kolejność

| PR | Zakres | Zależność i kryterium |
|---|---|---|
| 1 — Build, runtime infrastructure and SELL | Powtarzalny Autotools, archiwum, testy PR, własność kontekstu i infrastruktura cache; persistent SELL/CSR: FP64, FP32/mixed, MPI/halo i block-friendly packing | Upstream. Bitowa regeneracja; brak SDK/linkowania, fallback, SELL mirror/refresh/tuning, FP32/MPI, dystrybucja. |
| 2 — Block Krylov and inverse pencil | Staged/resident block SpMM i Block FGMRES, rank deflation, diagonal callback; inverse pencil dla częstotliwości i wyboczenia jako jawne rozszerzenie eksperymentalnego API | PR1. Niezależne residua, ortogonalność, aliasing, niepełny blok, budżet, CPU recovery; stare symbole zachowane. |
| 3 — Explicit sparse and block preconditioners | TNS, ISAI FP64/packed/LS, FSAI, ParILUT, jawne block Jacobi/SPD/LU/ILU0; cache, refresh i transakcje faktoryzacji | PR1–2. Bez wyboru czasowego. Każdy operator ma własny commit i test host/device, granice pamięci/pracy, alokacje awaryjne, brak zmiany ILUT CPU. |
| 4 — Recycling and CalculiX composite/partition | FGCRO-DR z TNS, ISAI, FSAI i pakowaniem; MFAMG + ILUTP/ISAI LS, fixed weight, RAS i replay rozłącznych partycji; zachowane ograniczenia GCRO-DR | PR1–3. Sprawdzać W/Z/C, zmianę macierzy, cache hit/miss, forced fallback, odbudowę. Testy partycji, preconditioner composite i CalculiX replay. |
| 5 — Adaptive selection and reproducible research | Wszystkie istniejące `LIS_OPENCL_PRECON_AUTO` i warianty cache/oracle, FEA/Matrix Market benchmarki, polityki konfiguracji i kompletna dokumentacja | PR1–4. Moduł adaptacyjny oddzielony od CSR; jawna niedeterministyczność wyboru, niezależna certyfikacja, pełny koszt; pomiary fizycznego GPU bez twierdzeń o przyspieszeniu na podstawie PoCL. |

## Reguły dekompozycji

1. Każdy PR powstaje na końcu poprzedniego, ale zawiera wyłącznie powiązane delty, a nie cały diff z eksperymentalnej gałęzi. Rozdzielać według symboli i hunków, nie tylko nazw plików: `lis_matvec_csr.c`, `lis_opencl_ilu.h`, `lis_opencl_state.h`, `lis_opencl_context.h`, `lis_opencl_gmres.h` i testy są współdzielone.
2. W każdym PR oddzielić zmiany ręczne, testy i generowane pliki. Zachować przypięte wersje generatorów; nie regenerować vendorowych makr nieprzypiętym `autoreconf`. Stare `config/missing` pochodzi z upstreamu i może ostrzegać; niezależne odświeżenie helpera wymaga osobnego uzasadnienia.
3. Nie usuwać publicznych symboli i nie zmieniać ABI istniejących struktur. Nowy `lis_eigen_block_inverse_pencil` jest rozszerzeniem API, nie zerwaniem ABI. Zachować `lis_bfg_diag_precon`; ewentualne ukrycie deklaracji omówić osobno, aby nie pozbawić istniejących użytkowników źródłowej kompatybilności.
4. Zcentralizować własność statycznego cache'u i zasobów OpenCL przed wydzieleniem implementacji do osobnych jednostek `.c`. Prywatne `.inc` jest etapem pośrednim bez dodatkowych cache'ów per TU. Wprowadzać jawne obiekty własności, testy wielokrotnego cleanup, fault injection, ASan/UBSan i testy kolejkowania.
5. Zachować wszystkie zmienne środowiskowe, ale opisać najczęściej używane w krótkiej dokumentacji użytkowej; zaawansowane opcje pozostają w tabeli referencyjnej. Nie zmieniać wartości domyślnych ani znaczenia istniejących opcji.
6. Historyczne 9 JSON-ów i 2 dzienniki zabezpieczono w `lis-opencl-historical-evidence.zip` z SHA256SUMS. Na tym etapie nie skasowano ich z drzewa. `git grep` wskazuje odwołania do JSON-ów tylko w README i manifestach, nie w kodzie lub testach; przed przeniesieniem poprawić README i manifest oraz ponowić test archiwum. W upstreamie link do stabilnego archiwum/referencji, nie do wygasających artefaktów CI.

## Bramki akceptacyjne

- Każdy PR: build CPU-only, OpenCL bez SDK, kernel-runtime PoCL, stosowne testy MPI/FP32, test dystrybucji i obowiązkowe regresje wcześniejszych PR. W razie niezaliczenia nie przesuwać stosu.
- Dla PR3–5: wykaz aktualnych trybów i wszystkich istniejących testów; niewykonywane jeszcze testy z późniejszego PR mają jawną zależność, nie są usuwane.
- Ostatni PR: pełne 10/10 z workflow 72, wszystkie 66 wcześniejsze kroki eksperymentalne + nowe testy, porównanie symboli i porównanie drzewa z docelową uporządkowaną referencją. Żadnej zmiany tolerancji, żadnego zastąpienia certyfikacji wyłącznie wynikiem fallback CPU.
- Pomiary na fizycznym GPU: przynajmniej dwa profile sprzętowe, realne macierze CalculiX (statyka, nieliniowe, częstotliwość/wyboczenie), wall time całego solve, setup/transfer, cache cold/warm, liczba iteracji, residual i pamięć. Brak sprzętu = brak twierdzenia o przyspieszeniu.

## Stan pierwszego etapu

Lokalnie: kompilacja `liblis.a` i trzech testów bez autoreconf, 20/20 polityk z ASan/UBSan, 14/14 testów narzędzi, CPU Krylov, brak zależności dynamicznej OpenCL, kompletność archiwum 92/92 plików, identyczny zestaw 1237 globalnie zdefiniowanych symboli wobec referencji. Zmienione pliki generowane względem upstreamu: tylko trzy `Makefile.in`. Zdalny runner CI 74 zainstalował dokładne wersje Autoconf 2.72 / Automake 1.18.1 po weryfikacji SHA-256, wygenerował trzy manifesty z zachowanymi makrami Libtool 2.4.6 i potwierdził czystą ponowną regenerację. Diffy zostały odtworzone z tego zdalnego kandydata i zweryfikowane na poziomie drzewa Git. Pełne ponowne 10/10 jeszcze w toku. Nie jest to jeszcze zrealizowany stos pięciu PR-ów ani gotowa do publikacji gałąź; to plan dekompozycji i pierwsze sprawdzone poprawki.
