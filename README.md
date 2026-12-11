# Metody Bayesowskie – projekty

Zbiór czterech projektów zrealizowanych w ramach przedmiotu **Metody Bayesowskie**
(Informatyka i Ekonometria, Wydział Zarządzania, Kraków 2026).

**Autorki:** Wiktoria Bąk, Kinga Maciasz, Andżelika Wójcik
**Narzędzia:** R (m.in. `ggplot2`, `dplyr`, `readxl`, `coda`, `mclust`, `bayesm`, `factoextra`), R Markdown

Projekty prowadzą od prostych przykładów wnioskowania bayesowskiego, przez bayesowską
regresję liniową i metody MCMC, aż po bayesowskie grupowanie powiatów.
Projekty 2–4 korzystają z danych o powiatach w Polsce z Banku Danych Lokalnych GUS.

---

## Projekt 1 – Podstawy wnioskowania bayesowskiego
`projekt-1-wnioskowanie-bayesowskie/`

Szacowanie średniej w rozkładzie normalnym o znanym odchyleniu standardowym,
z aktualizacją rozkładu a posteriori po każdej kolejnej obserwacji.

- **Część A** – średnia waga jabłka: dyskretny rozkład a priori (5 możliwych wartości średniej),
  15 obserwacji. Porównanie estymatora bayesowskiego z estymatorem MNW.
- **Część B** – średnia waga jajka klasy M: normalny rozkład a priori N(58; 3,04²),
  17 obserwacji. Analiza zawężania się rozkładu a posteriori wraz z napływem danych.

## Projekt 2 – Bayesowska regresja liniowa
`projekt-2-regresja-bayesowska/`

Model regresji wielorakiej wyjaśniający **gęstość zaludnienia powiatów** (dane z 2024 r.)
za pomocą: wskaźnika urbanizacji, powierzchni, liczby urodzeń, salda migracji i wynagrodzeń.

- rozkłady a priori wyznaczone na podstawie modelu MNK dla danych z 2022 r.,
- estymatory bayesowskie i przedziały HPDI porównane z klasyczną MNK,
- analiza predykcyjna, ocena jakości modeli i bayesowskie badanie istotności zmiennych.

## Projekt 3 – Regresja bayesowska z próbnikiem Gibbsa
`projekt-3-regresja-gibbs/`

Kontynuacja Projektu 2 na tych samych danych. Estymacja dwóch wariantów modelu metodą MCMC
(próbnik Gibbsa):

- model z homoskedastycznością składnika losowego i niezależnymi rozkładami a priori,
- model rozszerzony o heteroskedastyczność reszt.

## Projekt 4 – Bayesowskie grupowanie powiatów
`projekt-4-grupowanie-bayesowskie/`

Grupowanie powiatów (dane z 2023 r.) na podstawie 6 zmiennych: gęstości zaludnienia,
przyrostu naturalnego, stopy bezrobocia, wynagrodzeń, wydatków powiatu na mieszkańca
i liczby przestępstw.

- metody klasyczne: k-średnich i metoda Warda,
- bayesowski model mieszaninowy Gaussa estymowany metodą MCMC,
- porównanie metod (indeks ARI), interpretacja klastrów, analiza niepewności przypisania
  powiatów do grup oraz wrażliwości na liczbę klastrów (k = 2, 3, 4).

Raport w formie HTML wygenerowany z R Markdown.

---
