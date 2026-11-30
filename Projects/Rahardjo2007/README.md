# Rahardjo2007

Reprodução da **Série B** de H. Rahardjo, T. H. Ong, R. B. Rezaur e E. C. Leong (2007), *Factors controlling
instability of homogeneous soil slopes under rainfall*, J. Geotech. Geoenviron. Eng. 133(12):1532–1543.

- Talude homogêneo de 10 m a 45° (Fig. 2), nível d'água inicial 5 m abaixo do pé subindo 7° para dentro do maciço,
  sucção inicial limitada a 75 kPa.
- Três solos (Tabela 1): f10,-4, f50,-5 e f100,-6 (Fredlund-Xing com a = 10, 50 e 100 kPa, n = m = 1, θs = 0,45;
  k_w = k_s Θ⁴; c' = 10 kPa, φ' = φ^b = 26°, γ = 20 kN/m³).
- Sete intensidades por solo, chuva de 24 h, FS até 48 h (Fig. 5); FS mínimo contra a intensidade (Figs. 6 e 7, com mais
  7 pontos que só aparecem nelas); a posição do nível d'água no FS mínimo (Tabelas 3 e 5).
- Modelos do transiente (`modelo=`):
  - **(iii)**, o padrão: esqueleto rígido e ar passivo, só a percolação da água (o SEEP/W do artigo);
  - **(ii)**: acoplado (esqueleto elástico, E = 20 MPa e ν = 0,3, que o artigo não dá), ar passivo;
  - **(i)**: acoplado e com o ar ativo (p_a = 0 só na superfície; k_ra de Brooks–Corey, λ = 3, piso 1e-4).
- FS pelo SRM (o artigo usa o Bishop simplificado do SLOPE/W), com as pressões do transiente congeladas.
- Resultado do (iii): reproduz o artigo dentro do erro de leitura das figuras (relatório em `relatorio/`). O (i) é a
  base para uma Eq. 6 corrigida para o FS com ar ativo.

## Executável

`Rahardjo2007 [solo=f10|f50|f100] [I=<mm/h>] [modelo=iii|ii|i] [E=2e4] [nu=0.3] [tempos=artigo|<k>h|t1,t2,...]
[horas=48] [dt=0.1] [nref=4] [dx=1] [eta0=0.003] [r=1.15] [etamax=0.025] [saida=rah] [so_transiente=0|1]
[grava_malha=<prefixo>] [campos=t1,t2,...]` (veja o cabeçalho do `main.cpp`). Saídas: `<pre>_fs.csv` e
`<pre>_nivel.csv`, com `<pre>` = `<saida>_<solo>_<I>` no (iii) e `<saida>_<modelo>_<solo>_<I>` nos outros.

## As hipóteses do artigo (testes no PC)

Opções do executável para testar as simplificações do artigo. Os padrões são os do artigo:
- `retencao=fx|vg avg= nvg=`: a curva de retenção;
- `krw=potencia|mualem`: o k_rw. O Mualem é tabelado até S_e = 1 − 10⁻³ (`MualemTabelado.h`), por causa de n < 2;
- `kra=bc|mualem`: o k_ra;
- `chi=constante|sw` e `phib=`: o χ da resistência;
- `gama=constante|mistura gamas=`: o peso específico;
- `chuva_vertical=0|1`: a chuva normal à face ou por metro de projeção horizontal;
- `rotulo=`: acrescentado ao prefixo dos arquivos.

O van Genuchten equivalente a cada solo é o ajuste por mínimos quadrados em S_w de 0 a 75 kPa (`relatorio/hidraulica.py`):

| solo | α (1/kPa) | n | erro máximo em S_w |
|---|---|---|---|
| f10 | 0,17225 | 1,3246 | 0,014 |
| f50 | 0,04386 | 1,2653 | 0,007 |
| f100 | 0,02639 | 1,2190 | 0,004 |

A retenção fica quase igual, mas as permeabilidades mudam muito:
- O Mualem com esse n dá um k_rw 13 a 170 vezes menor que o S⁴ do artigo entre 10 e 75 kPa.
- O Mualem do ar dá um k_ra 12 a 300 vezes maior que o Brooks–Corey.

Os testes (f50 a 36 mm/h, FS de 6 em 6 h) estão em `~/projects/runs/rahardjo2007/pc_hipoteses` (`roda.sh` e
`casos.txt`). A comparação com a rodada base do fermi sai do `relatorio/hipoteses.py`.

## Campanha no fermi (`cluster/`)

`cluster/casos.txt` tem as 28 rodadas do (iii), e `cluster/casos_i.txt` e `cluster/casos_ii.txt` as mesmas com o (i) e
o (ii) (FS de hora em hora), 7 por nó e 3 threads cada (`rah.sbatch`): os 4 nós rodam todas de uma vez. A conferência de malha
(`cluster/casos_malha.txt`) e os campos do (iii) (`cluster/casos_campos.txt`) rodam no PC com o mesmo `rah.sbatch`
(`SAIDA=... EXE=... CASOS_ARQ=... PARALELO=3 THREADS=4 ./rah.sbatch`).

No fermi a campanha usa uma cópia própria do código (`~/neopz-rah`, um worktree do `~/neopz-master`), para não mexer
nos arquivos das outras campanhas. O projeto vai do PC para `~/rah_src` por rsync e é copiado para lá antes de compilar.
Um comando por vez, no terminal do PC:

```bash
# 1. mandar o projeto
rsync -a ~/projects/neopz-master/Projects/Rahardjo2007 ~/projects/neopz-master/Projects/CMakeLists.txt diogo@fermi.cesup.ufrgs.br:rah_src/
# 2. copiar, compilar (so o que mudou) e submeter o (i) em $DATA/rahardjo2007_i
ssh diogo@fermi.cesup.ufrgs.br 'nohup setsid bash -c "set -x; cp -a ~/rah_src/Rahardjo2007 ~/rah_src/CMakeLists.txt ~/neopz-rah/Projects/ && cd ~/neopz-rah/Projects/Rahardjo2007/cluster && JOBS=12 ./compilar.sh && SAIDA=/mnt/data/diogo/rahardjo2007_i CASOS_ARQ=\$PWD/casos_i.txt ./submeter.sh 4" > ~/rah_lanca_i.log 2>&1 < /dev/null & echo lancado'
# 3. acompanhar
ssh diogo@fermi.cesup.ufrgs.br 'tail -n 3 ~/rah_lanca_i.log; squeue -u diogo; cd ~/neopz-rah/Projects/Rahardjo2007/cluster && SAIDA=/mnt/data/diogo/rahardjo2007_i CASOS_ARQ=casos_i.txt ./rah.sbatch resumo | tail -n 8'
# 4. o (ii) em $DATA/rahardjo2007_ii, com o mesmo executavel (o casos_ii.txt e o casos_i.txt com modelo=ii). Foi
#    lancado junto com a volta do f100_I5.4 do (i), que ficou com a trava vazia (veja abaixo): o primeiro submeter.sh,
#    sem job na fila, libera a trava
ssh diogo@fermi.cesup.ufrgs.br 'cd ~/neopz-rah/Projects/Rahardjo2007/cluster && sed "s/modelo=i\b/modelo=ii/" casos_i.txt > casos_ii.txt && SAIDA=/mnt/data/diogo/rahardjo2007_i CASOS_ARQ=$PWD/casos_i.txt PARALELO=1 THREADS=12 ./submeter.sh 1 && SAIDA=/mnt/data/diogo/rahardjo2007_ii CASOS_ARQ=$PWD/casos_ii.txt ./submeter.sh 4 && squeue -u diogo'
```

Etapa 2 (`cluster/casos_etapa2.txt`, 408 rodadas, ~1 dia em 4 nós): o piso de k_ra (`kramin=`), a duração da chuva
(`chuva=`, 6, 12, 48, 72 e 144 h, modelos iii e i) e os 6 solos que separam a de k_s (`a=`, `ks=`). Lançada por um processo no nó
de login que espera não haver mais jobs `rah2007` na fila (o (ii) usa a mesma build), copia, compila e submete:

```bash
rsync -a ~/projects/neopz-master/Projects/Rahardjo2007 ~/projects/neopz-master/Projects/CMakeLists.txt diogo@fermi.cesup.ufrgs.br:rah_src/
ssh diogo@fermi.cesup.ufrgs.br 'nohup setsid bash -c "until q=\$(squeue -h -u diogo -n rah2007 -o %i) && [ -z \"\$q\" ]; do sleep 120; done; set -x; cp -a ~/rah_src/Rahardjo2007 ~/rah_src/CMakeLists.txt ~/neopz-rah/Projects/ && cd ~/neopz-rah/Projects/Rahardjo2007/cluster && JOBS=12 ./compilar.sh && SAIDA=/mnt/data/diogo/rahardjo2007_etapa2 CASOS_ARQ=\$PWD/casos_etapa2.txt ./submeter.sh 4" > ~/rah_lanca_etapa2.log 2>&1 < /dev/null & echo lancado'
```

Download: `cluster/baixar.sh etapa2`. A etapa 2 terminou em 28/11/2026: 408 de 408 rodadas sem erro, em 22,4 h em 4 nós.
Os resultados estão na Seção 10 do relatório. Saem do `relatorio/etapa2.py`, que o `gera.sh` chama:
- os gráficos de FS × tempo de cada duração (6 a 144 h);
- a conferência da aproximação "FS no fim da chuva" da Seção 9.7, com as rodadas de 6 e 12 h;
- o FS mínimo contra a intensidade e a Eq. 6 por duração;
- os 9 solos da grade a × k_s (FS mínimo contra I/k_s, Eq. 6, queda do (i), maior p_a);
- os parâmetros da Eq. 6 contra L_s = k_s D/Δθ_0. Com a ≥ 50 kPa, os pontos caem numa curva só nos dois modelos;
  o a = 10 kPa foge dela;
- os dados das equações corrigidas: `tab/etapa2_fsmin.csv`, `tab/etapa2_t1.csv` e `tab/etapa2_forte.csv`.

As equações corrigidas (Seção 10.7) saem do `relatorio/eq_corrigidas.py`, que o `gera.sh` chama depois do `etapa2.py`.
São duas, cada uma com as constantes dos modelos (iii) e (i), ajustadas aos solos com a ≥ 50 kPa:
- o FS mínimo: uma sigmoide de Weibull em x = I_r/k_s, com A, x_s e q em função de L_s;
- o instante t_1 em que o FS chega a 1: k_s t_1/Δθ_0 = G_∞ + β/(x − x_c)^ρ. Lida ao contrário, é o limiar de
  intensidade e duração.

Trava órfã: no (i), o `.trava` do f100_I5.4 foi criado vazio no instante em que os 28 processos pegavam casos (um soluço do
sistema de arquivos do fermi), e nenhum processo o rodou. O `resumo` agora mostra esses casos como "trava vazia"; o
`submeter.sh`, sem job `rah2007` na fila, libera as travas dos casos sem `fim`.

Download no PC: `cluster/baixar.sh` (o iii, para `~/projects/runs/rahardjo2007/fermi`), `cluster/baixar.sh i` (para
`fermi_i`) e `cluster/baixar.sh ii` (para `fermi_ii`). Relatório: `relatorio/gera.sh`.

## Verificação com o CODE_BRIGHT (Seção 11 do relatório)

O transiente do modelo (iii) foi conferido com o CODE_BRIGHT (UPC), versão 2026_10, rodando no Linux pelo Wine. O caso
é o f50 a 36 mm/h, com o van Genuchten equivalente nos dois programas e a mesma malha. O p_w difere no máximo 1,1 kPa.
- `codebright/`: a instalação, o formato dos arquivos e os scripts `gera_cb.py` (a entrada do CODE_BRIGHT) e
  `compara.py`. Veja o `codebright/README.md`.
- As rodadas ficam em `~/projects/runs/codebright_rahardjo`: `cb_iii_vg` (CODE_BRIGHT) e `neopz_vg` (NeoPZ com
  `retencao=vg`).
- Figuras, tabelas e macros: `relatorio/codebright.py`, que o `gera.sh` chama.

### O ar ativo e a Fig. 8 com o CODE_BRIGHT (29-30/11/2026)

- **O f50 a 36 mm/h no modelo (i)** (Seção 11.3): o FS das pressões do CODE_BRIGHT difere do NeoPZ no máximo 0,003;
  o p_w, 0,7 kPa; o p_a onde há ar livre, 0,24 kPa. Onde não há ar (S_a ~ 0) o p_a não tem sentido físico e difere até
  8,9 kPa: o NeoPZ o espalha pelo piso de k_ra, e no CODE_BRIGHT ele é a pressão do ar dissolvido.
- **A Fig. 8** (Seção 11.4): as 42 rodadas do CODE_BRIGHT rodam no PC (`codebright/roda_cb.sh`, campos de 6 em 6 h).
  No fermi, em `$DATA/rahardjo2007_cb`, rodam a referência do NeoPZ com as mesmas hipóteses (`cluster/casos_cb_vg.txt`)
  e o FS das pressões do CODE_BRIGHT (`cluster/casos_cb_ext.txt`, com os campos em `$DATA/cb_campos`). O download é
  `cluster/baixar.sh cb`.
- **Opções novas do `Rahardjo2007`:**
  - `externo=<prefixo>`: o FS (o mesmo SRM) com as pressões de outro programa, lidas de `<prefixo>_<t>h.csv` (x, y,
    p_w, p_a em kPa, nos nós da malha do transiente), sem o transiente;
  - a coluna `pa_livre` dos `_fs.csv`, nos dois modos: a maior p_a onde há ar livre (S_a >= 0,1 % e fora das laterais;
    no topo do trecho da lateral com p_w fixa, a p_w presa ao nível inicial dá p_a > p_w sem ar);
  - `newton_verbose=<h>`: imprime as iterações do Newton do transiente a partir de h (diagnóstico).
- **O piso de k_ra na referência do (i):** com 1e-4, 5 das 21 rodadas pararam no Newton (f10 a 360 e 900, f50 a 54, 90
  e 180 mm/h, entre 12,6 e 27,7 h). O resíduo chega ao ruído (|r_p| ~ 1e-10), mas o incremento de pressão não passa no
  critério de 1e-6 kPa. O p_a da zona saturada fica preso só pelo piso de k_ra, e com o passo cortado esse modo fica
  quase singular: o incremento dele fica em ~1e-3 kPa, e a busca linear bloqueia a convergência (`newton_verbose=27`
  mostra isso no f50 a 54). Folgar o critério não resolveu (até 1e-2 kPa, e um critério no resíduo). O piso de 1e-3
  resolve, e no f50 a 36 mm/h muda o p_w no máximo 0,04 kPa e o p_a com ar livre 0,06 kPa. O `casos_cb_vg.txt` agora
  tem `kramin=1e-3` no (i); as rodadas refeitas gravam `_kra0.001` no nome. Testes no PC:
  `~/projects/runs/codebright_rahardjo/teste_tolp` e `teste_kramin`.
- **Comandos do fermi** (no PC, um de cada vez; os dois `ssh` sobrevivem à queda da VPN):

```bash
# 1. o código
rsync -a ~/projects/neopz-master/Projects/Rahardjo2007 ~/projects/neopz-master/Projects/ChuvaAdaptativa ~/projects/neopz-master/Projects/UnsatAdensamento ~/projects/neopz-master/Projects/CMakeLists.txt diogo@fermi.cesup.ufrgs.br:rah_src/
# 2. compilar e submeter a referência (3 jobs) e a ChuvaAdaptativa (3 jobs)
ssh diogo@fermi.cesup.ufrgs.br 'nohup setsid bash -c "set -x; cp -a ~/rah_src/Rahardjo2007 ~/rah_src/ChuvaAdaptativa ~/rah_src/UnsatAdensamento ~/rah_src/CMakeLists.txt ~/neopz-rah/Projects/ && cd ~/neopz-rah/Projects/Rahardjo2007/cluster && JOBS=12 ./compilar.sh && SAIDA=/mnt/data/diogo/rahardjo2007_cb CASOS_ARQ=\$PWD/casos_cb_vg.txt ./submeter.sh 3 && cd ~/neopz-rah/Projects/ChuvaAdaptativa/cluster && JOBS=12 ./compilar.sh && ./submeter.sh 3" > ~/rah_lanca_cb.log 2>&1 < /dev/null & echo lancado'
# 3. os campos do CODE_BRIGHT e o FS deles (1 job)
rsync -am --include='*/' --include='campo_*h.csv' --exclude='*' ~/projects/runs/codebright_rahardjo/fig8/ diogo@fermi.cesup.ufrgs.br:/mnt/data/diogo/cb_campos/ && ssh diogo@fermi.cesup.ufrgs.br 'nohup setsid bash -c "until grep -q \"saida: /mnt/data/diogo/rahardjo2007_cb\" ~/rah_lanca_cb.log 2>/dev/null; do sleep 60; done; cd ~/neopz-rah/Projects/Rahardjo2007/cluster && SAIDA=/mnt/data/diogo/rahardjo2007_cb CASOS_ARQ=\$PWD/casos_cb_ext.txt ./submeter.sh 1" > ~/rah_lanca_ext.log 2>&1 < /dev/null & echo lancado'
```
