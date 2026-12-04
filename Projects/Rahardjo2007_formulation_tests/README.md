# Rahardjo2007_formulation_tests

O modelo completo das Eqs. 7.5 e 7.6 do `formulacao/balanco_massa` (`eq:fracapw`, `eq:fracapa`) roda no talude da
Série B de Rahardjo et al. (2007). Junto com ele rodam as variantes simplificadas, para medir o que cada hipótese do
artigo muda no FS.

- **Caso:** solo f50 (a = 50 kPa, k_s = 1e-5 m/s), chuva de 18 mm/h (0,5 k_s) por 24 h, transiente até 48 h.
- **Saídas:** o FS de 6 em 6 h; p_w, p_a e as tensões nas linhas de controle LC1 (x = 20 m) e LC2 (x = 35 m) de hora
  em hora.
- **Execução:** tudo no PC: 10 rodadas por solo, mais a caulinita com K_s = 21 GPa em cada um.

## Relatório

`relatorio/relatorio_formulacao.pdf`: o modelo, a verificação, os resultados do f50 e os solos de Hong Kong, com as
figuras de `resultados*/figs`. Para refazer: `sh relatorio/gera.sh`, que gera as tabelas a partir dos CSV
(`relatorio/tabelas.py`) e compila o PDF.

## O modelo

- **Transiente: o modelo (i) do artigo.**
  - Acoplado, com ar ativo (p_a = 0 só na superfície).
  - Esqueleto elástico (E = 20 MPa, ν = 0,3), partindo do estado geostático.
  - A malha (7098 triângulos, 35018 equações), o dt de 0,1 h e os contornos são os do `Rahardjo2007`.
- **Termos das Eqs. 7.5 e 7.6, todos presentes:**
  - α S ε̇_v;
  - C_ww, C_wa, C_aw e C_aa, com η = (α − n)/K_s e os χ_w e χ_a tangentes;
  - n S_w/K_w e n S_a/p_abs;
  - a gravidade do ar;
  - os dois termos do gradiente da massa específica, cada um com um fator:
    - c_w · q_w·∇p_w/K_w, que é novo;
    - c_a · q_a·∇p_a/p_abs, que o material da biblioteca já tem com c_a = 1.
- **Onde está cada parte:**
  - O `TPZMatUnsaturatedUPwPa` não foi editado. O material `TUnsatCompleto` (`MaterialCompleto.h`) deriva dele (pelo
    `HPMaterial`). Ele soma c_w T_w na equação da água e (c_a − 1) T_a na do ar, com os jacobianos.
  - O grão entra pelo `SetBiot(α, K_s)` da biblioteca: α = 1 − K/K_s, com K = E/[3(1 − 2ν)] = 16,7 MPa.
- **FS:** pelo SRM (4 níveis adaptativos), com as pressões do transiente congeladas e α = 1 na resistência. A tensão de
  Bishop usa o χ da rodada.
- **Φ1 das figuras:** vem das tensões efetivas nas linhas de controle, com o mesmo material do FS.

### Os grãos

K = 16,7 MPa, n = 0,45, r = K/K_s, α = 1 − r. Para comparar, n/K_w = 2,0e-7 1/kPa.

| grão | K_s (GPa) | r | η (1/kPa) | fonte |
|---|---|---|---|---|
| quartzo | 37 | 4,5e-4 | 1,5e-8 | Mavko et al. (2009), Tab. A.4.1, p. 459 (Carmichael 1989) |
| arenito (fragmento com os poros fechados) | 8,0 | 2,1e-3 | 6,9e-8 | Wang (2000), Tab. C.1: K drenado do Berea |
| matéria orgânica (querogênio) | 2,9 | 5,7e-3 | 1,9e-7 | Mavko et al. (2009), Tab. A.4.1, p. 461 (Blangy 1992; Carmichael 1989) |
| caulinita | 1,5 | 1,1e-2 | 3,6e-7 | Mavko et al. (2009), Tab. A.4.1, p. 458 (Woeber et al. 1963): amostra porosa |
| caulinita com K_s de argila | 21 | 7,9e-4 | 2,6e-8 | Mavko et al. (2009), Tab. A.4.1, p. 459: "Gulf clays" de Tosaya (ρ = 2,6 g/cm³) |

Todos os K_s foram conferidos nas fontes. O Mavko et al. (2009), 2ª ed., está em `~/Dropbox/books/` (arquivo
`geokniga-therockphysicshandbook...pdf`; Tab. A.4.1 nas pp. 458–461, pp. 472–475 do PDF).

Notas sobre os grãos:
- **Quartzo.** A Tab. A.4.1 tem quatro linhas para o quartzo: 36,5 a 37,9 GPa. O valor de 37 GPa é a linha de
  Carmichael (1989).
- **Arenito.** Com os poros ligados, o grão de arenito é quartzo: os K_s' dos arenitos da Tab. C.1 do Wang ficam entre
  31 e 42 GPa. Por isso o arenito entra como fragmento poroso, com o K drenado do Berea.
- **Caulinita.** Os 1,5 GPa vêm de Woeber et al. (1963), "Elasticity of selected rocks and minerals", Geophysics 28.
  A densidade dada na mesma linha é 1,58 g/cm³, mas a do mineral é cerca de 2,6 g/cm³. Logo, a medida foi feita numa
  amostra porosa: 1,5 GPa é o módulo do agregado, não o do grão sólido. A mesma referência dá valores baixos para
  outros minerais; a augita, por exemplo, aparece com 13,5 GPa, contra 94,1 de outra fonte. É o menor valor de argila
  da tabela. As "Gulf clays", extrapoladas de rochas argilosas para 100 % de argila, têm 21 GPa (Tosaya, ρ = 2,6 g/cm³)
  e 25 GPa (Han, ρ = 2,55 g/cm³), na p. 459. Usado como K_s, 1,5 GPa exagera a compressibilidade do grão, e o efeito
  dessa rodada é um teto. Por isso a caulinita foi rodada também com os 21 GPa de Tosaya (`caulinita_21GPa`; os
  resultados estão abaixo).

### As 10 rodadas

| id | grão | χ | c_w (q_w·∇p_w/K_w) | c_a (q_a·∇p_a/p_abs) |
|---|---|---|---|---|
| `completo` | quartzo | 1 | 1 | 1 |
| `sem_w` | quartzo | 1 | 0 | 1 |
| `sem_a` | quartzo | 1 | 1 | 0 |
| `sem_wa` | quartzo | 1 | 0 | 0 |
| `sw` | quartzo | S_w | 1 | 1 |
| `sw_sem_wa` | quartzo | S_w | 0 | 0 |
| `se` | quartzo | S_e | 1 | 1 |
| `arenito` | arenito | 1 | 1 | 1 |
| `organico` | matéria orgânica | 1 | 1 | 1 |
| `caulinita` | caulinita | 1 | 1 | 1 |

A variante `artigo` (grão incompressível, χ = 1, c_w = 0, c_a = 1) é o modelo (i) do artigo. Ela fica fora das 10: é a
verificação contra o `Rahardjo2007`. Nas figuras, o (i) do artigo vem da rodada já feita no fermi e aparece em cinza.

Uma 11.ª rodada em cada solo, pedida depois: `caulinita_21GPa`, a caulinita com os 21 GPa das "Gulf clays"
(`variante=caulinita Ks=2.1e7 rotulo=21GPa`). Ela fica fora do `roda_todos.sh` e do `lista`.

## Verificação (`Rahardjo2007_formulation_tests verificacao`, < 1 s)

1. **Teste de Taylor do jacobiano global.**
   - Montagem: faixa não saturada 2 × 1 m, K_w = 1000 kPa, dt = 600 s.
   - Resultado: ordem 2,0000 nas seis combinações (c_w, c_a) = (0, 1), (1, 1), (1000, 1), (0, 0), (0, 101) e
     (1000, −99). Com fatores grandes, os termos ficam do tamanho da condução, e um erro neles derrubaria a ordem
     para 1.
2. **Colunas 1D permanentes com solução analítica** (faixa de 10 m sem gravidade, p de 0 a 100 kPa).
   - Soluções exatas:
     - água saturada: exp(c_w p_w/K_w) é linear em x;
     - ar com S_w fixo: p_abs^(1 + c_a) é linear em x (com c_a = 1, p_abs² é linear: o gás ideal isotérmico).
   - O erro da média de cada vertical de nós cai com h²; a razão entre as malhas de 0,2 m e 0,1 m fica entre 4,2 e
     4,6. O erro nos nós tem ainda um modo xadrez de ordem h, que vem da faixa de triângulos.

     | fase | c | erro h = 0,2 (kPa) | erro h = 0,1 (kPa) | razão |
     |---|---|---|---|---|
     | água | 0 | 3e-14 | 3e-14 | exata |
     | água | 1 | 1,7e-6 | 3,8e-7 | 4,6 |
     | ar | 0 | 1,4e-7 | 1,4e-7 | exata (sobra o k_ra) |
     | ar | 1 | 1,1e-3 | 2,4e-4 | 4,6 |
     | ar | 2 | 1,0e-2 | 2,2e-3 | 4,6 |

     Com c = 1, a solução exata se afasta da reta até 1,25 kPa na água e 8,26 kPa no ar.
3. **Identidade com o Rahardjo2007** (`variante=artigo horas=6`).
   - FS(6 h) = 1,82098, pa_max = 12,9991 kPa e infiltrado = 8,00735 m³/m: os números do fermi_i.
   - p_w, p_a e as tensões nas linhas são idênticos de hora em hora.

## Como rodar

Na pasta de build:

```
cd ~/projects/neopz-master-build-release/Projects/Rahardjo2007_formulation_tests
NP=5 PZ_THREADS=3 sh roda_todos.sh ~/projects/neopz-master/Projects/Rahardjo2007_formulation_tests/resultados
```

O `roda_todos.sh` faz três coisas:
1. roda a verificação e para se ela falhar;
2. roda as 10 variantes, 5 de cada vez com 3 threads cada;
3. faz as figuras.

Para refazer só as figuras: `python3 figuras.py resultados`.

A `caulinita_21GPa` roda à parte, dentro de cada pasta de resultados, com o `solo=` da pasta (f50, cdg ou coluvio):

```
PZ_THREADS=5 <build>/Rahardjo2007_formulation_tests variante=caulinita Ks=2.1e7 rotulo=21GPa solo=f50 > log_caulinita_21GPa.txt
```

Outras opções: `Rahardjo2007_formulation_tests lista` lista as variantes, e `variante=<id>` roda uma. As opções `grao=`,
`Ks=`, `chi=1|sw|se`, `termo_w=`, `termo_a=` e `linhas_dt=`, mais as do `Rahardjo2007`, mudam uma variante (ver o
cabeçalho do `main.cpp`).

## Figuras (`resultados/figs`) e tabela (`resultados/resumo.csv`)

Seguem o estilo das figuras do artigo (`paper/scripts/linhas_comum.py`). Há três grupos, e cada um tem o `completo`
(preto) e três variantes (azul, laranja e verde-água, com tracejados diferentes):
- termos: `sem_w`, `sem_a`, `sem_wa`;
- χ: `sw`, `sw_sem_wa`, `se`;
- grãos: `arenito`, `organico`, `caulinita`.

As figuras:
- `linhas_<grupo>`: FS(t) e os perfis em 24 h em LC1 e LC2 (p_w, p_a, p_a − p_w, S_w, Φ1), como a `linhas_f50`;
- `pontos_<grupo>`: FS(t) e as histórias em P1 e P2 (5 m de profundidade), como a `pontos_f50`;
- `linhas_tempo_completo`: os perfis do `completo` de 6 em 6 h, como a `linhas_tempo_f50`;
- `diferencas`: |FS − FS_completo|, max|Δp_w| e max|Δp_a| nas duas linhas no tempo, em escala log. O Δp_a só conta nós
  com ar livre nas duas rodadas (S_a ≥ 0,1 %). No FS aparecem as linhas de 0,002 e 0,01. Na linha dos grãos entra também
  a `caulinita_21GPa`, na cor da `caulinita`, com traço cheio. Uma 4.ª cor da paleta (o amarelo) não passou no
  validador: fica perto demais do laranja.

O `resumo.csv` traz, por rodada:
- o FS nos 9 instantes, o FS mínimo e os maiores |ΔFS|, |Δp_w| e |Δp_a| para o `completo`;
- o pa_max, o infiltrado em 24 h e 48 h, o maior |Δε_v| desde o estado geostático e o tempo de cálculo.

## Curvas de retenção de Fredlund & Rahardjo (1993) e os solos residuais de Hong Kong

`retencao/curvas_livro.py` digitaliza curvas do livro. O procedimento:
1. a página do PDF é renderizada a 400 dpi;
2. as curvas são rastreadas pelos pixels escuros entre as linhas de grade (precisão ~0,005 em θ e ~5 % em ψ);
3. cada curva é ajustada a Fredlund–Xing com C(ψ) = 1, a forma do driver, e a van Genuchten sem resíduo.

Saídas: `retencao/curvas_livro.csv` e `curvas_livro.pdf/png`.

| id | solo | fonte | θ_s | FX a (kPa), n, m | S_w(75 kPa) | k_s (m/s) | c' (kPa), φ', γ |
|---|---|---|---|---|---|---|---|
| `cdg` | granito completamente decomposto (residual), Hong Kong | Fig. 11.83, Tabs. 11.8 e 11.9 (Ng 1988) | 0,40 | 4,77; 6,32; 0,276 | 0,46 | 7e-6 | 10; 38°; 19,6 |
| `coluvio` | colúvio sobre o granito, Hong Kong | idem | 0,41 | 8,98; 1,00; 0,723 | 0,53 | 3e-5 | 10; 35°; 19,6 |
| `turfa` | turfa jovem oligotrófica (orgânico) | Fig. 3.7 (Koorevaar et al. 1983) | 0,50 | VG α = 0,066, n = 1,11 | 0,85 | — | — |
| `argila_marinha` | argila marinha | Fig. 3.7 | 0,58 | 112; 0,43; 0,77 | 0,83 | — | — |
| `loess` | silte de loess | Fig. 3.7 | 0,51 | 79; 0,5; 2,0 | 0,59 | — | — |

- **Granito decomposto (`cdg`):** entrada de ar em ~5 kPa, queda até θ ≈ 0,21 em 20 kPa e depois uma cauda longa. Fica
  bem mais seco que o f50 (S_w = 0,70 em 75 kPa).
- **Colúvio:** fica entre o f10 e o f50.
- **Turfa e argila marinha:** quase não perdem água até 75 kPa, então nelas há pouco ar.
- **Outras curvas do livro, não digitalizadas:**
  - Regina clay (Fig. 3.6);
  - solos compactados de Escario (Fig. 13.5);
  - argila siltosa (Fig. 13.7);
  - gizes (Fig. 13.27);
  - argila de Londres (Fig. 13.30);
  - Aiken clay loam (Fig. 6.17);
  - rejeito de areia fina (Fig. 6.18);
  - as areias de Brooks & Corey com λ (Fig. 5.8).

**Os solos `cdg` e `coluvio` no driver** (`solo=cdg` e `solo=coluvio`):
- usam a geometria, o nível d'água inicial e o limite de 75 kPa de sucção do Rahardjo;
- o que muda é o solo: retenção, θ_s, k_s, c', φ' e γ;
- a chuva é 0,5 k_s: 12,6 mm/h no `cdg` e 54 mm/h no `coluvio`;
- χ = 1 fica com φ^b = φ' do solo.

Para rodar as 10 variantes em cada um:

```
SOLO=cdg NP=5 PZ_THREADS=3 sh roda_todos.sh ~/projects/neopz-master/Projects/Rahardjo2007_formulation_tests/resultados_cdg
SOLO=coluvio NP=5 PZ_THREADS=3 sh roda_todos.sh ~/projects/neopz-master/Projects/Rahardjo2007_formulation_tests/resultados_coluvio
```

As figuras saem do `figuras.py <pasta> solo=<solo>`. Nesses dois solos não há referência do fermi.

## Resultados

### f50, 18 mm/h (`resultados/`, 10 rodadas de ~28 min, 5 em paralelo no PC, e a `caulinita_21GPa`, ~14 min)

| id | FS 0 h | FS 24 h | FS 48 h | max\|ΔFS\| (t) | max\|Δp_w\| (kPa) | max\|Δp_a\| (kPa) | p_a máx (kPa) |
|---|---|---|---|---|---|---|---|
| `completo` | 2,09799 | 1,13870 | 1,59911 | — | — | — | 46,33 |
| `sem_w` | 2,09799 | 1,13870 | 1,59910 | 7e-6 | 5e-4 | 5e-4 | 46,33 |
| `sem_a` | 2,09799 | 1,14696 | 1,60255 | 0,0116 (30 h) | 0,86 | 1,14 | 46,22 |
| `sem_wa` | 2,09799 | 1,14696 | 1,60254 | 0,0116 (30 h) | 0,86 | 1,14 | 46,22 |
| `sw` | 1,86567 | 1,06527 | 1,51312 | 0,232 (0 h) | 0,46 | 0,33 | 46,39 |
| `sw_sem_wa` | 1,86567 | 1,07505 | 1,51763 | 0,232 (0 h) | 0,58 | 1,01 | 46,27 |
| `se` | igual ao `sw` | | | | | | |
| `arenito` | 2,09799 | 1,13857 | 1,59911 | 1,3e-4 (24 h) | 0,011 | 0,008 | 46,34 |
| `organico` | 2,09799 | 1,13840 | 1,59913 | 5,5e-4 (6 h) | 0,036 | 0,028 | 46,34 |
| `caulinita` | 2,09799 | 1,13829 | 1,59916 | 1,2e-3 (6 h) | 0,073 | 0,056 | 46,35 |
| `caulinita_21GPa` | 2,09799 | 1,13869 | 1,59911 | 1,9e-5 (12 h) | 0,0023 | 0,0018 | 46,33 |
| (i) do artigo, fermi | 2,09799 | 1,13872 | 1,59910 | 3e-5 | 3e-3 | 2e-3 | 46,33 |

As diferenças são para o `completo`: no FS, de 6 em 6 h; nas pressões, de hora em hora nas duas linhas de controle. O
Δp_a só conta nós com ar livre.

**O que se conclui no f50:**
1. **Termo da água, q_w·∇p_w/K_w: desprezível.**
   - Muda o FS em menos de 1e-5 e as pressões em menos de 1e-3 kPa.
   - A ordem de grandeza confirma: |q_w|·|∇p_w|/K_w ~ 1e-5 · 10 / 2,2e6 ≈ 5e-11 1/s, contra ~1e-6 1/s da infiltração.
   - Desprezá-lo, como no artigo, está certo.
2. **Termo do ar, q_a·∇p_a/p_abs: pesa um pouco.**
   - Sem ele, o p_a muda até 1,1 kPa e o p_w até 0,9 kPa.
   - O FS sobe 0,008 em 24 h e até 0,012 em 30 h, perto do limite de 0,01.
   - O artigo já o inclui (o material da biblioteca tem esse termo). Removê-lo não economiza nada e, no f50, erra para
     o lado contra a segurança (no colúvio de Hong Kong, o sinal muda depois da chuva; veja abaixo).
3. **χ de Bishop: é o que mais muda.**
   - Com χ = S_w o FS cai 0,23 no início, 0,073 em 24 h e 0,086 em 48 h.
   - As pressões quase não mudam (até 0,5 kPa). O χ age pela resistência e, um pouco, pela deformação do esqueleto, cujo
     |Δε_v| máximo cai de 3,5e-3 para 2,6e-3.
   - Com χ = S_w, tirar os dois termos muda o FS em +0,010 em 24 h, quase o mesmo que com χ = 1 (+0,008). O peso dos
     termos não depende do χ.
   - χ = S_e deu exatamente o mesmo que χ = S_w: a retenção de Fredlund–Xing com C(ψ) = 1 não tem S_r, então S_e = S_w.
4. **Grão: efeito pequeno.**
   - As pressões crescem em proporção a Δr = r − r_quartzo (r = K/K_s), com o mesmo coeficiente para os três grãos:
     |Δp_w| ≈ 6,8 Δr kPa e |Δp_a| ≈ 5,2 Δr kPa.
   - No FS, o max|ΔFS| vai de 1,3e-4 (arenito) a 1,2e-3 (caulinita), na resolução do FS (abaixo). No nível 0 do SRM,
     (FS − FS_completo)/Δr fica entre −0,02 e −0,10 até 30 h e fica positivo depois de 42 h. O "pico em 6 h" do
     orgânico e da caulinita na tabela é um salto do nível final; no nível 0, os três grãos dão −0,02 em 6 h.
   - Do quartzo ao grão incompressível do artigo, as retas das pressões preveem 3,1e-3 kPa (p_w) e 2,3e-3 kPa (p_a). A
     diferença medida entre o `completo` e o (i) do artigo é 3,2e-3 e 2,1e-3 kPa. No FS, é 2,3e-5 pelos níveis (6 casas
     decimais; a tabela dá 2,7e-5 porque o FS do fermi tem 6 algarismos). A diferença entre os dois é o grão de
     quartzo; o termo da água muda as pressões em só 5e-4 kPa, um sexto disso.
   - Caulinita com os 21 GPa de argila (Δr = 3,4e-4, 31 vezes menos que com 1,5 GPa): as retas dos outros três grãos
     previam 2,33e-3 kPa em p_w e 1,78e-3 kPa em p_a; a rodada deu 2,32e-3 e 1,77e-3. No FS, 2,1e-5 no nível 0 e
     1,8e-5 no final (12 h), com a mesma razão (FS − FS_completo)/Δr dos outros grãos no nível 0 (−0,047 em 18 h,
     contra −0,048). É menos que a diferença entre o quartzo e o grão incompressível (2,6e-5), porque |Δr| é menor.

**Resolução do FS.** O FS de cada instante vem de 5 níveis do SRM. O nível 0 usa a `TriGMesh(1)`, a mesma em todas as
rodadas; os outros refinam onde √J2(ε_p) ≥ 0,1 do maior. Duas escolhas discretas podem mudar entre rodadas quase
iguais: quais elementos passam do limiar de 10 %, e as iterações de Newton de cada passo do arc-length, que definem o
passo seguinte. O caminho para quando F sobe menos de 0,001 num passo (`fTolPatamar`). Quando uma escolha muda, o FS
salta até ~1e-3. Por isso, uma diferença de FS abaixo de ~1e-3 só vale quando o nível 0 e o final concordam (coluna
`niveis` dos `_fs.csv`; tabela `relatorio/tabelas/tab_custos.tex`). As pressões vêm do transiente e não têm esse
problema.

**Conclusão:** das hipóteses do artigo, as de grão incompressível e sem o termo q_w são seguras neste problema. A
escolha de χ = 1 é a única que muda o FS de forma relevante.

### Solos residuais de Hong Kong (`resultados_cdg/`, `resultados_coluvio/`)

20 rodadas (10 por solo) de ~23 min, 5 em paralelo no PC, sem falhas, mais a `caulinita_21GPa` em cada solo (~15
min). Chuva de 0,5 k_s por 24 h: 12,6 mm/h no CDG e 54 mm/h no colúvio.

O custo de cada hipótese nos três solos, como max_t |FS − FS_ref| de 0 a 48 h, de 6 em 6 h. Em cada solo, a primeira
coluna é o nível 0 do SRM (a mesma malha em todas as rodadas) e a segunda, o nível final:

| variante (contra o `completo`) | f50 nível 0 | f50 final | CDG nível 0 | CDG final | colúvio nível 0 | colúvio final |
|---|---|---|---|---|---|---|
| `sem_w` (termo da água) | 7e-6 | 7e-6 | 6e-6 | 1e-5 | 1,2e-5 | 6,6e-4 (salto) |
| `sem_a` (termo do ar) | 0,0100 | 0,0116 | 1,8e-3 | 2,4e-3 | 7,7e-3 | 7,8e-3 |
| `sw` (χ = S_w; `se` igual) | 0,176 | 0,232 | 0,660 | 0,812 | 0,465 | 0,589 |
| `sw_sem_wa` contra `sw` | 0,0116 | 0,0120 | 1,8e-3 | 1,7e-3 | 6,1e-3 | 5,4e-3 |
| `arenito` | 3,8e-4 | 1,3e-4 | 5,0e-5 | 1,2e-4 | 5,2e-5 | 7,9e-4 (salto) |
| `organico` | 5,5e-4 | 5,5e-4 | 1,6e-4 | 8,7e-4 (salto) | 1,7e-4 | 1,6e-4 |
| `caulinita` (K_s = 1,5 GPa) | 7,0e-4 | 1,2e-3 | 3,2e-4 | 8,0e-4 | 3,4e-4 | 3,3e-4 |
| `caulinita_21GPa` (K_s = 21 GPa) | 2,1e-5 | 1,8e-5 | 1,1e-5 | 1,2e-5 | 1,1e-5 | 1,0e-5 |
| (i) do artigo | 2,6e-5 | 2,3e-5 | — | — | — | — |
| FS mínimo do `completo` (24 h) | 1,139 | | 1,675 | | 1,223 | |
| p_a máximo do `completo` (kPa) | 46,3 | | 10,1 | | 45,2 | |

`sem_wa` dá o mesmo que `sem_a` nos três solos. Os detalhes de cada solo (FS em 0, 24 e 48 h e as diferenças nas
pressões) estão em `resultados_cdg/resumo.csv` e `resultados_coluvio/resumo.csv`.

**O que se conclui nos solos de Hong Kong:**
1. **O completo.**
   - CDG: o FS vai de 3,21 a 1,67 em 24 h e volta a 1,94 em 48 h. A frente desce ~7 m e não chega ao nível d'água
     (11,9 m em LC1, 9,3 m em LC2). Abaixo dela, o solo fica seco (S_w ≈ 0,48), e p_a não passa de 10 kPa.
   - Colúvio: o FS vai de 2,91 a 1,22 em 24 h e volta a 2,04 em 48 h. A frente chega ao nível d'água em 24 h, e p_a
     chega a 45 kPa, como no f50.
2. **Termo da água: desprezível**, ~1e-5 nos dois solos. O 6,6e-4 do colúvio é um salto do nível final em 36 h; nos
   níveis 0 a 3, a diferença é 1,2e-5.
3. **Termo do ar: o peso acompanha p_a**, de 2,4e-3 (CDG, 10 kPa) a 7,8e-3 (colúvio, 45 kPa). O sinal muda com o solo e
   o instante, porque tirar o termo tem dois efeitos:
   - p_a e p_w caem. Com o termo, o ar se expande ao escoar para pressões menores, e esse volume a mais também precisa
     sair. Sem ele, o ar sai mais fácil, e p_w cai junto com p_a (a sucção quase não muda). Com χ = 1, o FS sobe. No
     f50, isso vale em todos os nós com ar livre e em todas as horas; no CDG, até 36 h.
   - Entra mais água. Em 24 h, o infiltrado sobe 0,09 m³/m no f50 (0,3 %), 0,02 no CDG (0,1 %) e 0,66 no colúvio
     (0,9 %). No colúvio, depois de 36 h, p_w fica de 0,2 a 0,5 kPa maior em todos os nós com ar livre, e o FS cai.

   Por isso, no colúvio, sem o termo o FS fica 4,4e-3 acima em 6 h e 7,8e-3 abaixo em 42 h.
4. **χ de Bishop: de novo o que mais pesa, e mais que no f50.**
   - χ = S_w baixa o FS inicial em 0,81 (CDG) e 0,59 (colúvio), contra 0,23 no f50.
   - A perda (1 − S_w) s tan φ' a 75 kPa vale 11 kPa (f50), 32 kPa (CDG) e 25 kPa (colúvio): a mesma ordem.
   - Em 24 h, a diferença é 0,18 (CDG), 0,05 (colúvio) e 0,07 (f50). No CDG ela continua grande porque a frente é rasa
     e o solo abaixo dela continua seco. No colúvio, ela volta a 0,17 em 48 h, quando a sucção volta.
   - χ = S_e é de novo igual a χ = S_w.
5. **Grãos: as pressões são proporcionais a Δr.**
   - Em p_w, 1,9 Δr kPa (CDG) e 2,7 Δr kPa (colúvio), contra 6,8 no f50. Em p_a, 0,7 e 1,8 Δr kPa, contra 5,2.
   - No FS, ≤ 3,4e-4 no nível 0, onde (FS − FS_completo)/Δr ≈ −0,03 para os três grãos. No nível final, há saltos de
     até 8,7e-4.
   - A `caulinita_21GPa` cai nas mesmas retas: p_w muda 6,5e-4 kPa (CDG) e 9,2e-4 kPa (colúvio), a menos de 1 % do
     previsto, e o FS muda 1,1e-5 nos dois, com o nível 0 e o final de acordo.

**Conclusão nos três solos:** o termo da água e os grãos são desprezíveis. Com o K_s de uma argila (21 GPa), o grão
muda o FS em 1 a 2e-5, o mesmo que o termo da água; mesmo a caulinita de 1,5 GPa, um teto, fica na resolução do FS. O
termo do ar vale 0,002 a 0,012, com sinal que depende do solo, e deve ficar, como no artigo. A hipótese que pesa é χ = 1, e ela pesa mais nos solos residuais,
mais secos e com φ' maior.
