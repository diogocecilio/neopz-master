# ChuvaAdaptativa

A malha do transiente da chuva refinada por um indicador de erro, no talude da Série B de Rahardjo et al. (2007).

Pergunta: **quanto o FS, e a diferença entre o modelo (i) (ar ativo) e o (iii) (só a água), dependem da malha do
transiente?** No Rahardjo2007 a malha do transiente é fixa: camadas finas junto à superfície, colunas de 1 m e 35 018
equações. A conferência de malha do relatório (malha e passo pela metade, FS ≤ 0,008) foi feita só no modelo (iii).

## Método

Em cada nível k = 0, 1, …, `niveis`, o transiente roda do zero na malha G_k, com o FS (o SRM do Rahardjo2007) nos
instantes do artigo. A cada `ind_dt` horas (1 h por padrão), e nos instantes do FS, o programa calcula:

1. **O indicador de Zienkiewicz–Zhu** de cada triângulo K, para a p_w e, no modelo (i), também para a p_a (P1):
   η_K² = ∫_K |G*(p) − ∇p_h|² dΩ = |K|/12 (Σᵢ|eᵢ|² + |Σᵢeᵢ|²).
   - G* é o gradiente recuperado: a média dos gradientes dos triângulos vizinhos de cada vértice, pesada pela área,
     interpolada linearmente.
   - eᵢ = G*(vértice i) − ∇p_h(K).
2. **A marcação de Dörfler do instante:** o menor conjunto de triângulos com θ = 0,65 da soma de η_K². É a fração do
   `TPZAdaptMesh` do neopz antigo (pz-autoadaptive, 2019).

G_{k+1} divide a **união** dos conjuntos marcados em todos os instantes, pela bisseção conforme do
`UnsatModel::RefinedGeoMesh` (a mesma do fator). A malha fica fina onde a frente passou em algum momento. É uma malha
só para o transiente inteiro, sem transferência de solução entre malhas.

Com `marca=integral` há uma marcação de Dörfler só, feita na integral no tempo de η_K², pela regra dos trapézios nos
instantes do indicador. É o erro em L²(0, T) da seminorma H¹. Uma frente que passa depressa pesa pouco nele, e a
malha cresce menos que com a união.

## Executável

```
ChuvaAdaptativa [as opcoes do Rahardjo2007] [niveis=2] [theta=0.65] [ind_dt=1] [ind=auto|pw|pa|pw+pa]
                [marca=uniao|integral] [fs_niveis=todos|ultimo] [campos=t1,...]
```

`dx`, `eta0`, `r` e `etamax` dão a malha inicial. O padrão é a do Rahardjo2007; uma malha grossa mostra o que o
indicador refina sozinho.

Saídas, com `<pre>` = `<saida>_<modelo>_<solo>_<I>`:
- `<pre>_fs.csv`: as colunas do Rahardjo2007, mais o nível e o tamanho da malha;
- `<pre>_zz.csv`: η global e ‖∇p_h‖ de cada campo em cada instante, os marcados e a união;
- `<pre>_malha_n<k>.csv`: a malha de cada nível;
- `<pre>_campo_n<k>_<t>h.csv`: p_w, p_a e η_K² de cada triângulo nos instantes de `campos`.

## Piloto no PC (f50 a 18 mm/h, modelo iii, 4 threads)

| | nível 0 (malha do Rahardjo2007) | nível 1 |
|---|---|---|
| triângulos / equações | 6 860 / 35 018 | 12 334 / 62 436 (1 308 marcados: a união de 25 instantes até 24 h) |
| η global da p_w em 0 h e em 24 h (‖∇p_h‖ = 356 kPa) | 17,7 e 6,95 kPa | 13,3 e 4,30 kPa |
| transiente até 24 h | 157 s | 316 s |
| nível d'água em 24 h: crista, meio da face, pé (m) | 18,334; 18,675; 19,312 | 18,307; 18,663; 19,277 |

Com 80% mais triângulos, o nível d'água muda 1 a 3,5 cm e a infiltração não muda (32,03 m³/m): no (iii) a malha do
Rahardjo2007 já está convergida, como a conferência de malha do relatório tinha mostrado.

Em 6 h, com só 7 instantes, o nível 1 teve 10 114 triângulos, e o η da p_w caiu de 6,09 para 4,19 kPa. No modelo (i),
o η da p_a caiu de 4,61 para 3,02 kPa.

A partir da malha grossa (modelo i, 3 h), a malha foi de 784 para 1 562 e depois 4 355 triângulos, e o η da p_w em 3 h
caiu de 16,4 para 10,8 e depois 6,8 kPa. O crescimento de ×2 a ×3 por nível limita a campanha a 4 níveis a partir
dela.

O indicador marca três regiões:
- a frente de umedecimento junto à face e à crista;
- o pé;
- o joelho da condição inicial: a linha em que a sucção atinge o limite de 75 kPa, onde p_w muda de inclinação,
  6 a 8 m abaixo da crista.

## Relatório

`relatorio/relatorio_chuva_adaptativa.pdf` (`relatorio/gera.sh`) traz as malhas de cada nível, o campo do indicador, a
camada da pressão do ar e os gráficos de convergência (η, FS e nível d'água contra as equações). Os dados vêm dos
pilotos de 24 h em `~/projects/runs/chuva_adaptativa/piloto` e, quando houver, da campanha do fermi:

| piloto (f50 a 18 mm/h) | níveis (triângulos) | FS em 24 h |
|---|---|---|
| (iii), malha base | 6 860 → 12 334 | 1,4799 → 1,4817 |
| (i), malha base | 6 860 → 10 910 | 1,1387 → 1,1382 |
| (i), malha grossa, união | 784 → 1 733 → 5 332 | 1,1477 → 1,1434 → 1,1410 |
| (i), malha grossa, integral | 784 → 1 348 → 3 076 | (sem FS) |

A diferença (i) − (iii) em 24 h vai de −0,341 a −0,344: ela não depende da malha do transiente. O η da p_w cai
perto de N_eq^(−1/2). O η da p_a cresce a partir da malha grossa, por causa da camada do ar preso sob a superfície
saturada, e cai 21% na malha base.

## Campanha no fermi (`cluster/`)

**Resultado (30/11/2026, 12 rodadas sem erro, 1,2 a 6,5 h cada; relatório, Seção 6):** a malha do Rahardjo2007 está
convergida. Nos quatro casos, até 48 h, dois níveis (até 6 vezes mais equações) mudam o FS mínimo no máximo 0,002 no
(iii) e 0,003 no (i); a diferença (i) − (iii) muda no máximo 0,004, contra efeitos de −0,37 a +0,11. A malha grossa,
com 4 níveis, chega a 1,4815 (iii) e 1,1375 (i), contra 1,4815 e 1,1372 da base. A marcação integral faz o mesmo com
cerca de 40 % das equações da união.

`casos.txt` tem 12 rodadas:
- **4 casos × 2 modelos:** os quatro em que (i) e (iii) mais diferem no relatório: f10 a 900 mm/h, f50 a 18 e a 90,
  f100 a 5,4. Cada um com 2 níveis a partir da malha do Rahardjo2007.
- **f50 a 18 com `marca=integral`**, nos dois modelos.
- **f50 a 18 a partir de uma malha grossa**, nos dois modelos, com 4 níveis: colunas de 2,5 m e primeira camada com 2%
  da altura.

A campanha usa uma build e um bin próprios (`cluster/compilar.sh`), sem tocar na build do Rahardjo2007, e o `rah.sbatch`
do Rahardjo2007 com o nome de job `chuvaAd`: 4 processos de 5 threads por nó, 3 nós. Com a etapa 2 rodando, os jobs
ficam na fila e começam quando um nó vaga.

```bash
# 1. mandar o projeto (do PC)
rsync -a ~/projects/neopz-master/Projects/ChuvaAdaptativa ~/projects/neopz-master/Projects/UnsatAdensamento ~/projects/neopz-master/Projects/CMakeLists.txt diogo@fermi.cesup.ufrgs.br:rah_src/
# 2. copiar, compilar (build propria: 15 a 30 min na primeira vez) e submeter 3 jobs
ssh diogo@fermi.cesup.ufrgs.br 'nohup setsid bash -c "set -x; cp -a ~/rah_src/ChuvaAdaptativa ~/rah_src/UnsatAdensamento ~/rah_src/CMakeLists.txt ~/neopz-rah/Projects/ && cd ~/neopz-rah/Projects/ChuvaAdaptativa/cluster && JOBS=12 ./compilar.sh && ./submeter.sh 3" > ~/chuvaAd_lanca.log 2>&1 < /dev/null & echo lancado'
# 3. acompanhar
ssh diogo@fermi.cesup.ufrgs.br 'tail -n 3 ~/chuvaAd_lanca.log; squeue -u diogo; cd ~/neopz-rah/Projects/ChuvaAdaptativa/cluster && SAIDA=/mnt/data/diogo/chuva_adaptativa CASOS_ARQ=$PWD/casos.txt ../../Rahardjo2007/cluster/rah.sbatch resumo | tail -n 12'
```

Download no PC: `cluster/baixar.sh` (para `~/projects/runs/chuva_adaptativa/fermi`).
