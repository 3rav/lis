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

Benchmark został przygotowany i wysłany użytkownikowi. **Nie ma jeszcze wyników z uruchomienia benchmarku na jego komputerze.** Nie wymyślać przyspieszenia. Skrypt przeszedł lokalne testy parsera, generatora, konwersji RHS i trzy próby CPU. Pierwsze uruchomienie UCRT64 benchmarku nie zostało potwierdzone.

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

Oczekiwane archiwum: radeon-performance.zip. Poisson 3D 24^3=13824, 48^3=110592, 64^3=262144 niewiadomych, 4 konfiguracje CPU/CSR/SELL/SELL-tune, 3 powtórzenia = 36 pomiarów. Tolerancja 1e-8. Runner sprawdza fizyczny certyfikat, tożsamość gfx1200, liczbę iteracji i rzeczywiste użycie żądanej ścieżki, odrzuca fallback jako przyspieszenie. Następny benchmark:

```bash
python3 benchmark-lis-radeon-ucrt64.py opencl-cleanup-e9d86654.zip \
  --device 0 --threads 8 --jobs 8 --suite fgmres --sizes 24,48 \
  --repeats 3 --out radeon-preconditioners
```

CPU ILUT kontra GPU exact ILUT, ISAI, TNS-2. Dla realnej macierzy użyć --matrix K.mtx --rhs rhs.mtx, --suite fgmres; --spd tylko gdy właściciel potwierdzi SPD. RHS MatrixMarket vector coordinate (generator/normalizer konwertuje standardową kolumnę MatrixMarket). Zachować rzeczywiste wyniki (CSV/JSON/logi), porównać mediany całego czasu rozwiązania (setup+solve), iteration, precon, wall, process, residual, liczbę iteracji, pamięć i nieudane próby. Nie porównywać czasu kernela z całym czasem CPU. Poisson to syntetyczna macierz, nie rzeczywiste MES.

## 6. Otwarte zadania, kolejność i reguły

1. **Najbliższy krok:** odebrać radeon-performance.zip, zweryfikować zgodność commita, logów i certyfikatów, obliczyć rzeczywiste czasy oraz speedup dla poprawnych prób, zapisać wyniki w tym forku. Jeśli runner się wyłoży, zdiagnozować konkretny log, nie zmieniać kryteriów kwalifikacji dla uzyskania PASS.
2. Benchmark preconditionerów; następnie rzeczywiste macierze/RHS CalculiX (statyka/nieliniowe, częstotliwości/wyboczenie), cold/warm, reuse i próg GPU. Fizyczny K1100M nadal do sprawdzenia.
3. Audyt lis_opencl_ilu.h oraz lis_opencl_adaptive.inc: własność zasobów, cache, setup/refresh, allocation retry, stabilność, granice. Optymalizacja Block Gram dopiero po pomiarach. MPI: nie zastępować Allreduce lokalnym getenv; ewentualnie wykorzystać istniejące zbiorowe sprawdzenie opcji. Centralny parser konfiguracji, kompatybilność env. Nie usuwać funkcji.
4. Przygotować pięć zależnych PR (jeszcze nie wydzielono ani nie otwarto): (1) infrastruktura/build/runtime/SELL; (2) Block Krylov i inverse-pencil; (3) jawne preconditionery ILU/ISAI/TNS/FSAI/ParILUT/block; (4) recycling/CalculiX/MPI/partition; (5) adaptacyjne polityki i narzędzia pomiarowe. Każdy budowalny i testowany; rozdzielanie wg symboli/hunków, nie tylko plików. Historyczne raporty pozostawić w gałęzi badawczej, nie w docelowych PR. Pełny plan w pliku obok.
5. Utrwalić kwalifikowaną gałąź przez normalny push właściciela. Nie otwierać PR bez jego decyzji. Zachować stare referencje.

## 7. Jak wznowić w nowym chacie

Podaj ChatGPT link do tego pliku i polecenie: „Kontynuuj LIS OpenCL / CalculiX na moim forku 3rav/lis. Najpierw przeczytaj OPENCL-CCX-HANDOFF.md z gałęzi docs/opencl-ccx-progress, sprawdź obecny stan Git i ostatnie dowody. Nie powtarzaj wykonanych testów bez powodu. Aktualizuj ten plik po każdym etapie. Nie usuwaj funkcjonalności i nie otwieraj PR bez mojej zgody.”

Nowy chat powinien odczytać bieżący dokument przez połączony GitHub, sprawdzić SHA i bieżące CI, odebrać najnowszy wynik użytkownika i wykonać następny otwarty krok. Po każdej zmianie: dopisać datę, co zrobiono, ścieżki, dokładny commit, CI/artefakt, SHA-256 dowodów, PASS/FAIL wraz z zakresem oraz następne zadanie; commitować na docs/opencl-ccx-progress z kontrolą bieżącej wersji. Nie deklarować działania w tle ani traktować starej rozmowy jako źródła aktualnego stanu.

### Dziennik
- 2026-12-10: rebase 215/215, cleanup 1–5, CI 78 16/16, fizyczna kwalifikacja Radeon 43/43 po audycie, przygotowany benchmark wydajnościowy. Czekamy na wynik radeon-performance.zip. Ten dokument i kopie runnerów zapisano na osobnej gałęzi dokumentacyjnej, nie zmieniając gałęzi kodu.
