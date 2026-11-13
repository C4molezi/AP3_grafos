# Atividade Prática 3 – Caminhos mínimos entre todos os pares

Prof. Guilherme Schardong · UFSM – Campus Cachoeira do Sul

**Aluno:** Gabriel (matrícula 202513215)

Implementação do algoritmo de **Floyd-Warshall** e comparação experimental com o **Dijkstra executado a partir de cada vértice**, incluindo reconstrução de caminhos, detecção de ciclos negativos, métricas do grafo (excentricidade, raio, diâmetro, centro) e os dois itens opcionais (ordem dos laços e versão vetorizada com numpy).

---

## 1. Como executar

Requisitos: Python 3 (testado com 3.12), `matplotlib` (somente para o gráfico) e `numpy` (somente para o item opcional 6.2; se não estiver instalado, o experimento simplesmente o ignora). Nenhuma biblioteca de grafos foi usada.

```bash
python fw.py --input exemplos/cidades.txt --origem SC --destino SM
python fw.py --input exemplos/cidades.txt --metricas
python fw.py --input exemplos/ciclo_negativo.txt
```

Opções extras de `fw.py` (todas opcionais):

| Opção | O que faz |
|---|---|
| `--comparar ORIGEM` | compara Floyd-Warshall com as duas variantes de Dijkstra a partir de `ORIGEM` (Problema 4) |
| `--ordem-errada` | roda a versão com laços na ordem (i, j, k) e lista as entradas erradas (opcional 6.1) |
| `--numpy` | confere a versão vetorizada com a versão em Python puro (opcional 6.2) |

Opções de `experimento.py`: `--reps N` (repetições por medição, padrão 5, mínimo 3), `--semente S`, `--sem-numpy`, `--saida arquivo.png`. A tabela vai para a saída padrão (Markdown) e o gráfico para `grafico.png`.

### Estrutura

```
atividade-fw/
  README.md
  fw.py            # leitura, Floyd-Warshall, caminhos, métricas, Dijkstra, opcionais e CLI
  experimento.py   # gerar_grafo, medições, tabela e gráfico
  grafico.png
  exemplos/
    cidades.txt  clrs.txt  ciclo_negativo.txt  dijkstra_negativo.txt
```

### Decisões de implementação

- **Formato de entrada:** `ORIGEM DESTINO PESO`; linhas vazias e iniciadas por `#` são ignoradas; pesos inteiros ou reais (inclusive negativos); arestas repetidas entre o mesmo par ordenado ficam com a de menor peso. Linha malformada ou peso inválido gera mensagem de erro com o número da linha.
- **Ordem dos vértices:** os vértices são ordenados alfabeticamente. Por isso as matrizes impressas têm as colunas em ordem diferente da tabela do enunciado para `cidades.txt` (CS, SM, RP, …); os valores são exatamente os mesmos.
- **Matriz de pesos:** 0 na diagonal e `math.inf` onde não há aresta. Um laço `u u w` com `w < 0` é um ciclo negativo de um vértice e é registrado como `W[u][u] = w`.
- **Predecessores:** `P[i][j]` é o vértice que antecede `j` em um caminho mínimo de `i` a `j` (`None` se `i == j` ou se não há caminho). Na atualização, `P[i][j] ← P[k][j]`.
- **Ciclo negativo:** ao final, o programa lista os vértices com `D[v][v] < 0`. Além disso, os pares `(u, v)` cuja distância é `-inf` (isto é, `u` alcança um vértice com `D[w][w] < 0` que alcança `v`) aparecem como `-inf` na matriz. Os demais pares continuam com distância e caminho corretos, e `--origem/--destino` continua funcionando para eles.
- **Dijkstra:** `heapq` com listas de adjacência, em duas variantes (ver Problema 4). A verificação "matriz do Dijkstra == matriz do Floyd-Warshall" roda automaticamente em todo grafo sem pesos negativos (comparação com tolerância para reais).

---

## 2. Resultados nos grafos de teste

Todas as saídas coincidem com as matrizes esperadas no enunciado.

| Grafo | Resultado |
|---|---|
| `cidades.txt` | Matriz idêntica à esperada. `SC → CA → SM`, distância 150; `SM → CS → RP`, distância 120; `d(CS,CP) = 110 ≠ d(CP,CS) = 70`. Dijkstra x n idêntico ao Floyd-Warshall. |
| `clrs.txt` | Matriz idêntica à esperada (ex.: `d(A,C) = -3`, `d(D,C) = -5`). Há pesos negativos, então a verificação com Dijkstra é ignorada. |
| `ciclo_negativo.txt` | Mensagem *"O GRAFO POSSUI CICLO NEGATIVO"* com os vértices **A, B, C** (`D[v][v] < 0`). |
| `dijkstra_negativo.txt` | Floyd-Warshall: `d(A,A)=0, d(A,B)=0, d(A,C)=3, d(A,D)=2`, como esperado. |

Exemplo de saída (`--origem SC --destino SM`):

```
Caminho mínimo de SC até SM: SC -> CA -> SM
Distância: 150
```

---

## 3. Respostas

### Problema 2 – Por que a reconstrução de caminhos deixa de fazer sentido com ciclo negativo?

Sem ciclo negativo, todo caminho mínimo pode ser tomado simples (um ciclo de peso ≥ 0 só piora ou mantém o peso). Logo existe um mínimo, e a cadeia `v, P[u][v], P[u][P[u][v]], …` termina em `u` depois de no máximo |V| − 1 passos.

Com um ciclo negativo alcançável a partir de `u` e que alcança `v`, dar mais uma volta no ciclo sempre diminui o peso: **não existe caminho mínimo**, e `d(u, v) = -∞`. O que o algoritmo deixa em `D` para esses pares é só um artefato (depende da ordem dos vértices e do número de atualizações, e não corresponde a nenhum caminho simples). A matriz `P` deixa de ser uma "árvore de caminhos": a cadeia de predecessores pode girar dentro do ciclo sem nunca chegar em `u`, e a função `caminho` levantaria um erro em vez de ficar em laço infinito (há um limite de |V| passos).

No exemplo `ciclo_negativo.txt` o efeito é ainda mais traiçoeiro: a reconstrução *termina* e devolve `A → B` (peso real 1), mas `D[A][B] = -1`. O valor de `D` e o caminho devolvido são inconsistentes, o que mostra que nenhum dos dois significa algo. Por isso o programa imprime `-inf` e se recusa a mostrar caminho para esses pares.

### Problema 3 – Métricas (`cidades.txt`)

Excentricidades calculadas a partir de `D` (em minutos):

| Cidade | CS | SM | RP | SC | CA | CP | RS | SS |
|---|--:|--:|--:|--:|--:|--:|--:|--:|
| `e(v)` – saída (máx. da **linha**) | **110** | 150 | 155 | 195 | 165 | 155 | 140 | 165 |
| `e_in(v)` – entrada (máx. da **coluna**) | **85** | 150 | 125 | 165 | 135 | 195 | 135 | 165 |

Saída: **raio = 110**, **diâmetro = 195** (`d(SC, CP)`), **centro = {CS}**. Entrada: raio = 85, diâmetro = 195, centro = {CS}.

**1. Centro de distribuição (minimizar o maior tempo de entrega *a partir* dele).** Deve-se escolher **Cachoeira do Sul (CS)**: é o vértice de menor excentricidade de saída (`e(CS) = 110`, o raio), ou seja, o centro do grafo. De CS qualquer cidade é alcançada em, no máximo, 110 min (o pior caso é CS → CP, justamente o trecho em obras). A segunda melhor opção seria Restinga Sêca (140).

**2. Minimizar o maior tempo de coleta (chegada *até* o centro).** Muda a direção da distância: em vez da excentricidade de saída `max_u d(v,u)` (linha de `D`), usa-se a de **entrada** `e_in(v) = max_u d(u,v)` (coluna de `D`, equivalente a calcular as métricas no grafo com todas as arestas invertidas). Como o grafo não é simétrico, as duas medidas diferem (por exemplo CP: 155 de saída, mas 195 de entrada, pois chegar em CP é caro). **Neste grafo a cidade escolhida é a mesma, CS**, mas com outro valor: 85 min (pior caso SC → CS) em vez de 110 min. A coincidência vale para estes dados; em geral o centro de saída e o de entrada podem ser vértices diferentes.

### Problema 4 – Dijkstra a partir de cada vértice

**Por que a comparação só vale com pesos não negativos?** O Dijkstra só é correto para pesos ≥ 0. Já o Floyd-Warshall aceita pesos negativos (sem ciclo negativo). Em um grafo com aresta negativa, o Dijkstra pode errar mesmo quando as distâncias estão bem definidas, então a matriz dele deixa de ser a referência. Por isso `fw.py` só faz a verificação automática (matriz inteira idêntica) em grafos sem pesos negativos.

**Teste em `dijkstra_negativo.txt` (origem A):** `python fw.py --input exemplos/dijkstra_negativo.txt --comparar A`

| vértice | Floyd-Warshall | Dijkstra (vértice finalizado) | Dijkstra (com reinserção) |
|---|--:|--:|--:|
| A | 0 | 0 | 0 |
| B | 0 | **1 (errado)** | 0 |
| C | 3 | 3 | 3 |
| D | 2 | **3 (errado)** | 2 |

**Qual propriedade deixa de valer?** O Dijkstra é guloso: quando o vértice com menor rótulo provisório é extraído da fila, o rótulo dele já é a distância final. Isso é verdade porque qualquer outro caminho até esse vértice passa por vértices com rótulo maior ou igual, e arestas não negativas não podem diminuir o total. Com aresta negativa essa garantia some. Aqui, B é extraído com rótulo 1 e finalizado, mas o caminho `A → C → B` custa `3 + (-3) = 0`, que só é descoberto depois, quando C é extraído.

**Por que a minha implementação errou?** A versão principal (`dijkstra(adj, origem)`) marca o vértice como **finalizado** ao extraí-lo e nunca mais o altera: ela fixa B = 1 e, em seguida, propaga D = 1 + 2 = 3. Resultado errado em B e D. A variante `reinsercao=True` só descarta entradas obsoletas (`d > dist[u]`) e permite reprocessar B quando ele melhora para 0, o que corrige D = 2. Acertar neste grafo, porém, não torna o algoritmo válido: sem a propriedade gulosa, essa variante perde a garantia de complexidade (pode reprocessar vértices muitas vezes, no pior caso de forma exponencial) e **não termina com ciclo negativo** (por isso há um limite de extrações). Para pesos negativos o correto é usar Bellman-Ford, Floyd-Warshall ou o algoritmo de Johnson.

### Problema 5 – Comparação experimental

**Metodologia.** Grafos gerados por `gerar_grafo(n, p, semente)` (`random.Random(semente + n)`, semente base 2026), pesos inteiros em [1, 100], `n ∈ {50, 100, 200}`, `p ∈ {0,05; 0,1; 0,25; 0,5; 1,0}`. Tempo medido com `time.perf_counter`, **mediana de 11 repetições** (`--reps 11`). A construção da matriz e da lista de adjacência fica fora da medição. Antes de medir, o próprio experimento confere que as matrizes do Floyd-Warshall, do Dijkstra x n e da versão numpy são idênticas em cada configuração. Ambiente: Python 3.12.3, execução única em uma máquina de uso geral; os tempos absolutos mudam de máquina para máquina, e entre execuções vi oscilações de ordem de ±15%, então diferenças menores que isso não são conclusivas.

**Tabela (tempo mediano em milissegundos; "Dijkstra x n" = Dijkstra a partir de cada um dos n vértices):**

| n | p | arestas | Floyd-Warshall (ms) | Dijkstra x n (ms) | FW numpy (ms) |
|--:|--:|--:|--:|--:|--:|
| 50 | 0.05 | 115 | 1.5 | 0.5 | 0.26 |
| 50 | 0.1 | 240 | 2.8 | 1.1 | 0.29 |
| 50 | 0.25 | 601 | 3.0 | 1.8 | 0.26 |
| 50 | 0.5 | 1196 | 2.7 | 2.9 | 0.34 |
| 50 | 1 | 2450 | 3.2 | 5.4 | 0.35 |
| 100 | 0.05 | 462 | 27.5 | 5.6 | 1.88 |
| 100 | 0.1 | 968 | 30.0 | 8.6 | 1.73 |
| 100 | 0.25 | 2465 | 24.8 | 14.7 | 1.84 |
| 100 | 0.5 | 4924 | 25.8 | 21.1 | 2.03 |
| 100 | 1 | 9900 | 27.2 | 36.5 | 2.20 |
| 200 | 0.05 | 1969 | 223.0 | 41.0 | 14.81 |
| 200 | 0.1 | 4028 | 213.1 | 59.4 | 11.16 |
| 200 | 0.25 | 10047 | 179.6 | 99.1 | 12.67 |
| 200 | 0.5 | 20029 | 229.9 | 170.3 | 14.07 |
| 200 | 1 | 39800 | 207.3 | 257.9 | 10.73 |


**1. Complexidade assintótica.**

- **Floyd-Warshall:** Θ(|V|³) tempo, **independente de |E|**, e Θ(|V|²) de memória (matrizes D e P). Esparso (|E| ≈ |V|): Θ(|V|³). Denso (|E| ≈ |V|²): Θ(|V|³).
- **Dijkstra a partir de cada vértice** (heap binário, fila com entradas obsoletas): |V| execuções de O((|V| + |E|) log |V|), ou seja, O(|V|(|V| + |E|) log |V|). Esparso: O(|V|² log |V|). Denso: O(|V|³ log |V|). (Com heap de Fibonacci o total seria O(|V|² log |V| + |V||E|), igual a O(|V|³) no caso denso.)

**2. A análise assintótica prevê o que foi medido? Em que situações cada abordagem foi mais rápida?**

*O que bate com a teoria:* (i) o tempo do Floyd-Warshall é praticamente **constante em p** (linhas quase planas no gráfico) e cresce cerca de 8× quando n dobra (≈ 3 → 27 → 207 ms em p = 1), como prevê Θ(|V|³); (ii) o tempo do Dijkstra x n **cresce com a densidade**, já que depende de |E|; (iii) em grafos esparsos o Dijkstra foi bem mais rápido, de ~3× (n = 50) a ~5× (n = 100 e 200) em p = 0,05; (iv) em grafos densos o Floyd-Warshall levou vantagem (p = 1: 27 ms contra 37 ms em n = 100 e 207 ms contra 258 ms em n = 200).

*Onde a prática diverge:* (a) a teoria sugere que o fator log |V| faria o Floyd-Warshall vencer já em densidades moderadas (|E| ≈ |V|²/log |V|, isto é, p da ordem de 0,1–0,2). Na prática o cruzamento ocorreu só perto de **p ≈ 0,5 a 1,0** (empate em n = 50, p = 0,5; Dijkstra ainda mais rápido em p = 0,5 para n = 100 e 200). A explicação é que a cota O(|E| log |V|) é pessimista: o heap só recebe um `push` quando uma relaxação *melhora* a distância, e isso acontece pouquíssimas vezes. Contei isso nos mesmos grafos: em n = 200 e p = 1 cada execução faz em média ~830 inserções na fila contra 39.800 arestas varridas (≈ 2%); para p = 0,05 são ~384 contra ~1.969 (≈ 20%). O custo real do Dijkstra fica então dominado pela varredura das arestas, Θ(|V||E|) com constante pequena (o `heapq` é implementado em C), e a constante dessa varredura é parecida com a do laço interno do Floyd-Warshall, daí o cruzamento só perto de |E| ≈ |V|². (b) Em Python puro, o custo do interpretador (uma iteração do laço interno custa dezenas de nanossegundos) e a constante de cada algoritmo pesam tanto quanto o expoente; as curvas só seguem a teoria em ordem de grandeza. (c) O Floyd-Warshall em grafos muito esparsos ganha um pouco com o desvio `if D[i][k] == inf: continue`, que elimina trabalho enquanto o grafo ainda tem muitos pares inalcançáveis; isso aparece em n = 50, p = 0,05 (1,5 ms contra ~3 ms nas demais densidades), e some logo que o grafo fica bem conectado. (d) Os grafos aleatórios com pesos em [1, 100] têm caminhos curtos e poucas melhorias de rótulo, o que favorece o Dijkstra, e n ≤ 200 é pequeno demais para que o crescimento assintótico se separe das constantes.

**3. Quando usar cada algoritmo?**

- **Floyd-Warshall:** quando é preciso a matriz completa de distâncias em grafos **densos** ou de tamanho moderado; quando há **pesos negativos** (sem ciclo negativo) ou é preciso **detectar ciclos negativos**; quando se quer um código curto e fácil de acertar (e de vetorizar). Memória Θ(|V|²) limita o uso a algumas poucas milhares de vértices.
- **Dijkstra (uma vez por origem):** grafos **esparsos** e/ou grandes, com **pesos não negativos**. É a melhor escolha também quando só interessam algumas origens (uma única execução resolve) e a memória Θ(|V| + |E|) é suficiente. Para grafos esparsos com pesos negativos o indicado é o algoritmo de Johnson (Bellman-Ford + Dijkstra).

### Problema 6 (opcional)

**6.1 – Ordem dos laços.** `floyd_warshall_ordem_errada(W)` usa a ordem (i, j, k). Em `clrs.txt` (`python fw.py --input exemplos/clrs.txt --ordem-errada`) **os resultados não coincidem**: duas entradas ficam erradas, `d(A,B) = 3` (correto: 1) e `d(A,C) = 8` (correto: −3). As outras 23 entradas coincidem com as da versão correta.

**Por que `k` precisa ser o laço mais externo?** O Floyd-Warshall é uma programação dinâmica cujo subproblema é `D⁽ᵏ⁾[i][j]` = menor peso de um caminho de `i` a `j` que usa **apenas** os vértices 1, …, k como intermediários, com a recorrência `D⁽ᵏ⁾[i][j] = min(D⁽ᵏ⁻¹⁾[i][j], D⁽ᵏ⁻¹⁾[i][k] + D⁽ᵏ⁻¹⁾[k][j])`. Ela exige que a camada k − 1 esteja **completa** (todos os pares já considerando os intermediários 1, …, k − 1) antes de começar a camada k; com `k` no laço externo, ao terminar a iteração k a matriz inteira representa a camada k. Com `k` no laço mais interno, cada célula `(i, j)` percorre todos os `k` de uma vez, usando `D[i][k]` e `D[k][j]` que ainda não incorporaram os outros intermediários. No exemplo, o caminho `A → E → D → C` (peso −3) precisa de dois intermediários: quando `(A,C)` é processada, `D[A][D]` ainda vale ∞ (só será melhorado depois, em `(A,D)`), então a combinação nunca é vista. Uma única passada nessa ordem equivale a uma rodada de relaxação sobre valores incompletos, e não à DP.

**6.2 – Versão vetorizada.** `floyd_warshall_numpy(W)` substitui os dois laços internos por uma operação de broadcasting: `np.minimum(D, D[:, k, None] + D[None, k, :], out=D)` para cada k. Resultado idêntico ao da versão em Python puro (verificado em todas as 15 configurações do experimento e nos grafos de teste). A coluna "FW numpy" da tabela e as curvas pontilhadas do gráfico mostram:

- a versão vetorizada é **de ~6× a ~20× mais rápida** que o Floyd-Warshall em Python puro (n = 200: 11–15 ms contra 180–230 ms; a vantagem é menor em n = 50, onde o custo fixo do numpy pesa mais) e continua **independente da densidade**;
- ela foi **mais rápida que o Dijkstra x n (em Python puro) em todas as 15 configurações**, inclusive nos grafos mais esparsos (n = 200, p = 0,05: 14,8 ms contra 41,0 ms).

**O que muda nas conclusões:** o gargalo em Python puro é o custo do interpretador, não a contagem de operações; vetorizado, o Floyd-Warshall executa os Θ(|V|³) passos em código compilado e passa a ganhar também onde a teoria favorecia o Dijkstra. Isso não invalida a análise assintótica: com n ≤ 200 as constantes dominam, e para grafos esparsos muito maiores (|V| na casa de dezenas de milhares) o Θ(|V|³) de tempo e o Θ(|V|²) de memória inviabilizam o Floyd-Warshall, mesmo vetorizado, enquanto o Dijkstra continua viável. A comparação justa entre os dois só é possível quando ambos estão implementados no mesmo "nível" (por exemplo, os dois em Python puro, ou os dois compilados). Limitações da versão numpy: devolve só `D` (sem matriz de predecessores) e, com ciclo negativo, a soma `inf + (-inf)` pode gerar `nan`.
