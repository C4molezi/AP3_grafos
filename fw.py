import argparse
import heapq
import math
import sys

INF = math.inf

def _converter_peso(texto, num_linha):
    """Converte o peso para int (se possível) ou float; rejeita NaN/infinito."""
    try:
        peso = int(texto)
    except ValueError:
        try:
            peso = float(texto)
        except ValueError:
            raise ValueError(f"linha {num_linha}: peso inválido {texto!r}") from None
    if isinstance(peso, float) and not math.isfinite(peso):
        raise ValueError(f"linha {num_linha}: peso não finito {texto!r}")
    return peso


def carregar_grafo(caminho):
    """Lê o grafo dirigido de um arquivo ``ORIGEM DESTINO PESO``.
    """
    arestas = {}
    nomes = set()
    with open(caminho, encoding="utf-8") as arq:
        for num_linha, linha in enumerate(arq, start=1):
            linha = linha.strip()
            if not linha or linha.startswith("#"):
                continue
            campos = linha.split()
            if len(campos) != 3:
                raise ValueError(
                    f"linha {num_linha}: esperado 'ORIGEM DESTINO PESO', "
                    f"obtido {linha!r}"
                )
            u, v, texto_peso = campos
            peso = _converter_peso(texto_peso, num_linha)
            nomes.update((u, v))
            if (u, v) not in arestas or peso < arestas[(u, v)]:
                arestas[(u, v)] = peso
    if not nomes:
        raise ValueError("o arquivo não contém nenhuma aresta")
    return sorted(nomes), arestas


def matriz_pesos(vertices, arestas):
    """Matriz de pesos W: 0 na diagonal, ``math.inf`` onde não há aresta.

    Um laço (u, u) de peso negativo é um ciclo negativo de um vértice e por
    isso vira ``W[u][u] < 0``; laços com peso >= 0 não alteram nada.
    """
    indice = {v: i for i, v in enumerate(vertices)}
    n = len(vertices)
    W = [[INF] * n for _ in range(n)]
    for i in range(n):
        W[i][i] = 0
    for (u, v), peso in arestas.items():
        i, j = indice[u], indice[v]
        if peso < W[i][j]:
            W[i][j] = peso
    return W


def lista_adjacencia(vertices, arestas):
    """Lista de adjacência: ``adj[i]`` é uma lista de pares ``(j, peso)``."""
    indice = {v: i for i, v in enumerate(vertices)}
    adj = [[] for _ in vertices]
    for (u, v), peso in arestas.items():
        adj[indice[u]].append((indice[v], peso))
    return adj


def floyd_warshall(W):
    n = len(W)
    D = [linha[:] for linha in W]
    P = [[i if (i != j and W[i][j] < INF) or (i == j and W[i][j] < 0) else None
          for j in range(n)] for i in range(n)]
    for k in range(n):
        Dk, Pk = D[k], P[k]
        for i in range(n):
            dik = D[i][k]
            if dik == INF:          # i não chega a k: nada a melhorar
                continue
            Di, Pi = D[i], P[i]
            for j in range(n):
                nova = dik + Dk[j]
                if nova < Di[j]:
                    Di[j] = nova
                    Pi[j] = Pk[j]
    return D, P


def caminho(P, u, v):
    """Reconstrói um caminho mínimo de u até v (índices) pela matriz P.
    """
    if u == v:
        return [u]
    if P[u][v] is None:
        return None
    n = len(P)
    rota = [v]
    atual = v
    while atual != u:
        atual = P[u][atual]
        if atual is None:
            return None
        rota.append(atual)
        if len(rota) > n:           # um caminho simples tem no máximo n vértices
            raise ValueError(
                "a cadeia de predecessores entrou em ciclo: o caminho "
                "passa por um ciclo negativo"
            )
    rota.reverse()
    return rota


def vertices_em_ciclo_negativo(D):
    """Índices v com D[v][v] < 0 (detecção de ciclo negativo)."""
    return [v for v in range(len(D)) if D[v][v] < 0]


def pares_indefinidos(D):
    """Conjunto dos pares (u, v) cuja distância é -inf (ciclo negativo no meio
    """
    n = len(D)
    negativos = vertices_em_ciclo_negativo(D)
    indef = set()
    for w in negativos:
        origens = [u for u in range(n) if D[u][w] < INF]
        destinos = [v for v in range(n) if D[w][v] < INF]
        for u in origens:
            for v in destinos:
                indef.add((u, v))
    return indef


def excentricidades(D, entrada=False):
    """Excentricidade de cada vértice.
    """
    n = len(D)
    if entrada:
        return [max(D[u][v] for u in range(n)) for v in range(n)]
    return [max(D[v]) for v in range(n)]


def metricas(D, entrada=False):
    """Devolve ``(ecc, raio, diametro, centro)``; centro é lista de índices.
    """
    ecc = excentricidades(D, entrada)
    raio = min(ecc)
    diametro = max(ecc)
    centro = [v for v, e in enumerate(ecc) if e == raio] if raio < INF else []
    return ecc, raio, diametro, centro


def dijkstra(adj, origem, reinsercao=False, limite_extracoes=2_000_000):
    n = len(adj)
    dist = [INF] * n
    dist[origem] = 0
    fila = [(0, origem)]
    heappop, heappush = heapq.heappop, heapq.heappush

    if not reinsercao:
        final = [False] * n
        while fila:
            d, u = heappop(fila)
            if final[u]:
                continue
            final[u] = True
            for v, w in adj[u]:
                if not final[v]:
                    nd = d + w
                    if nd < dist[v]:
                        dist[v] = nd
                        heappush(fila, (nd, v))
    else:
        extracoes = 0
        while fila:
            d, u = heappop(fila)
            if d > dist[u]:
                continue
            extracoes += 1
            if extracoes > limite_extracoes:
                raise RuntimeError(
                    "Dijkstra com reinserção não terminou "
                    "(provável ciclo negativo)"
                )
            for v, w in adj[u]:
                nd = d + w
                if nd < dist[v]:
                    dist[v] = nd
                    heappush(fila, (nd, v))
    return dist


def dijkstra_todos(adj, reinsercao=False):
    """Matriz de distâncias obtida executando Dijkstra a partir de cada vértice."""
    return [dijkstra(adj, s, reinsercao) for s in range(len(adj))]


def matrizes_iguais(A, B, tol=1e-9):
    """Compara duas matrizes de distâncias (inf == inf; tolerância p/ floats)."""
    for linha_a, linha_b in zip(A, B):
        for a, b in zip(linha_a, linha_b):
            if a == b:
                continue
            if math.isinf(a) or math.isinf(b):
                return False
            if not math.isclose(a, b, rel_tol=tol, abs_tol=tol):
                return False
    return True

def floyd_warshall_ordem_errada(W):
    """Versão INCORRETA com a ordem de laços (i, j, k): k é o laço mais interno.

    Serve apenas para o experimento do item 6.1; não use para resolver o problema.
    """
    n = len(W)
    D = [linha[:] for linha in W]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                nova = D[i][k] + D[k][j]
                if nova < D[i][j]:
                    D[i][j] = nova
    return D


def floyd_warshall_numpy(W):
    """Floyd-Warshall vetorizado: os dois laços internos viram uma operação
    de broadcasting. Só devolve D (sem predecessores). Requer numpy."""
    import numpy as np

    D = np.array(W, dtype=float)
    for k in range(D.shape[0]):
        np.minimum(D, D[:, k, None] + D[None, k, :], out=D)
    return D.tolist()


# Saída

def fmt(x):
    """Formata um número para a tabela (inteiros sem casas decimais)."""
    if x == INF:
        return "inf"
    if x == -INF:
        return "-inf"
    if isinstance(x, float):
        return f"{x:g}"
    return str(x)


def imprimir_matriz(D, vertices, titulo, indef=frozenset()):
    """Imprime a matriz alinhada; pares em ``indef`` aparecem como ``-inf``."""
    print(titulo)
    celulas = [[("-inf" if (i, j) in indef else fmt(D[i][j]))
                for j in range(len(D))] for i in range(len(D))]
    largura = max([len(v) for v in vertices] + [len(c) for l in celulas for c in l])
    print(" " * largura + "  " + "  ".join(v.rjust(largura) for v in vertices))
    for i, v in enumerate(vertices):
        print(v.ljust(largura) + "  " + "  ".join(c.rjust(largura) for c in celulas[i]))


def imprimir_metricas(D, vertices):
    """Imprime excentricidades, raio, diâmetro e centro (saída e entrada)."""
    n = len(vertices)
    fortemente_conexo = all(D[i][j] < INF for i in range(n) for j in range(n))
    if not fortemente_conexo:
        print("AVISO: o grafo não é fortemente conexo; há excentricidades infinitas.")
    for entrada, rotulo in ((False, "SAÍDA  e(v) = max_u d(v,u)  [tempo de entrega a partir de v]"),
                            (True, "ENTRADA e_in(v) = max_u d(u,v)  [tempo de coleta até v]")):
        ecc, raio, diam, centro = metricas(D, entrada)
        print(f"\nExcentricidade de {rotulo}:")
        for v, e in zip(vertices, ecc):
            print(f"  {v}: {fmt(e)}")
        nomes = ", ".join(vertices[c] for c in centro) if centro else "indefinido"
        print(f"  raio = {fmt(raio)} | diâmetro = {fmt(diam)} | centro = {{{nomes}}}")


def comparar_dijkstra(adj, D, vertices, origem):
    """Compara Floyd-Warshall e as duas variantes de Dijkstra a partir de ``origem``."""
    s = vertices.index(origem)
    classico = dijkstra(adj, s)
    try:
        reinserido = dijkstra(adj, s, reinsercao=True)
    except RuntimeError as erro:
        reinserido = None
        print(f"(Dijkstra com reinserção: {erro})")
    print(f"Distâncias a partir de {origem}:")
    cab = ["vértice", "Floyd-Warshall", "Dijkstra (finalizado)", "Dijkstra (reinserção)"]
    linhas = []
    for j, v in enumerate(vertices):
        linhas.append([
            v, fmt(D[s][j]),
            fmt(classico[j]) + ("" if classico[j] == D[s][j] else "  <-- ERRADO"),
            "-" if reinserido is None
            else fmt(reinserido[j]) + ("" if reinserido[j] == D[s][j] else "  <-- ERRADO"),
        ])
    larg = [max(len(cab[c]), *(len(l[c]) for l in linhas)) for c in range(4)]
    print("  ".join(cab[c].ljust(larg[c]) for c in range(4)))
    for l in linhas:
        print("  ".join(l[c].ljust(larg[c]) for c in range(4)))


# Programa principal
def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Caminhos mínimos entre todos os pares (Floyd-Warshall).")
    ap.add_argument("--input", required=True, help="arquivo do grafo (ORIGEM DESTINO PESO)")
    ap.add_argument("--origem", help="vértice de origem do caminho a exibir")
    ap.add_argument("--destino", help="vértice de destino do caminho a exibir")
    ap.add_argument("--metricas", action="store_true",
                    help="exibe excentricidade, raio, diâmetro e centro")
    ap.add_argument("--comparar", metavar="ORIGEM",
                    help="compara Floyd-Warshall com Dijkstra a partir de ORIGEM")
    ap.add_argument("--ordem-errada", action="store_true",
                    help="(opcional 6.1) executa a versão com laços na ordem i, j, k")
    ap.add_argument("--numpy", action="store_true",
                    help="(opcional 6.2) confere a versão vetorizada com numpy")
    args = ap.parse_args(argv)

    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")

    if (args.origem is None) != (args.destino is None):
        ap.error("--origem e --destino devem ser informados juntos")

    try:
        vertices, arestas = carregar_grafo(args.input)
    except (OSError, ValueError) as erro:
        print(f"Erro ao ler o grafo: {erro}", file=sys.stderr)
        return 2

    for nome in (args.origem, args.destino, args.comparar):
        if nome is not None and nome not in vertices:
            print(f"Erro: vértice {nome!r} não existe no grafo "
                  f"(vértices: {', '.join(vertices)})", file=sys.stderr)
            return 2

    W = matriz_pesos(vertices, arestas)
    adj = lista_adjacencia(vertices, arestas)
    D, P = floyd_warshall(W)
    n = len(vertices)
    print(f"Grafo: {n} vértices, {len(arestas)} arestas dirigidas.\n")

    # ciclo negativo 
    negativos = vertices_em_ciclo_negativo(D)
    tem_ciclo = bool(negativos)
    indef = pares_indefinidos(D) if tem_ciclo else frozenset()
    if tem_ciclo:
        lista = ", ".join(vertices[v] for v in negativos)
        print("*** O GRAFO POSSUI CICLO NEGATIVO ***")
        print(f"Vértices com D[v][v] < 0: {lista}")
        print("As distâncias (e os caminhos) entre pares que alcançam o ciclo não "
              "estão bem definidas (-inf);\nelas aparecem como -inf na matriz abaixo.\n")

    imprimir_matriz(D, vertices, "Matriz de distâncias (linha: origem; coluna: destino):", indef)

    # caminho 
    if args.origem is not None:
        u, v = vertices.index(args.origem), vertices.index(args.destino)
        print()
        if (u, v) in indef:
            print(f"Distância de {args.origem} até {args.destino}: -inf "
                  "(passa por um ciclo negativo); não há caminho mínimo.")
        else:
            rota = caminho(P, u, v)
            if rota is None:
                print(f"Não há caminho de {args.origem} até {args.destino}.")
            else:
                print(f"Caminho mínimo de {args.origem} até {args.destino}: "
                      + " -> ".join(vertices[x] for x in rota))
                print(f"Distância: {fmt(D[u][v])}")

    # métricas 
    if args.metricas:
        print()
        if tem_ciclo:
            print("Métricas não calculadas: o grafo possui ciclo negativo.")
        else:
            imprimir_metricas(D, vertices)

    # Dijkstra 
    tem_negativa = any(w < 0 for w in arestas.values())
    if args.comparar is not None:
        print()
        if tem_ciclo:
            print("Comparação com Dijkstra ignorada: o grafo possui ciclo negativo.")
        else:
            comparar_dijkstra(adj, D, vertices, args.comparar)
    elif not tem_ciclo:
        print()
        if tem_negativa:
            print("Verificação Floyd-Warshall x Dijkstra: ignorada (o grafo tem pesos "
                  "negativos; Dijkstra não é válido). Use --comparar ORIGEM para ver a diferença.")
        else:
            ok = matrizes_iguais(D, dijkstra_todos(adj))
            print("Verificação Floyd-Warshall x Dijkstra (matriz inteira): "
                  + ("OK, matrizes idênticas." if ok else "FALHOU, matrizes diferentes!"))
            if not ok:
                return 1

    # opcionais 
    if args.ordem_errada:
        print()
        E = floyd_warshall_ordem_errada(W)
        imprimir_matriz(E, vertices, "Matriz com laços na ordem (i, j, k) -- INCORRETA:")
        diffs = [(vertices[i], vertices[j], fmt(E[i][j]), fmt(D[i][j]))
                 for i in range(n) for j in range(n) if E[i][j] != D[i][j]]
        if diffs:
            print(f"\n{len(diffs)} entradas diferem da versão correta (origem, destino, errada, correta):")
            for d in diffs:
                print("  ", d)
        else:
            print("\nNeste grafo os resultados coincidem com os da versão correta.")
    if args.numpy:
        print()
        try:
            N = floyd_warshall_numpy(W)
        except ImportError:
            print("numpy não está instalado.")
        else:
            print("Versão numpy idêntica à versão em Python puro: "
                  + ("sim" if matrizes_iguais(D, N) else "NÃO"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
