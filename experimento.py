import argparse
import random
import statistics
import sys
import time

from fw import (dijkstra_todos, floyd_warshall, floyd_warshall_numpy,
                lista_adjacencia, matriz_pesos, matrizes_iguais)

NS = (50, 100, 200)
PS = (0.05, 0.1, 0.25, 0.5, 1.0)


def gerar_grafo(n, p, semente):
    rng = random.Random(semente)
    vertices = [str(i) for i in range(n)]
    arestas = {}
    for u in vertices:
        for v in vertices:
            if u != v and rng.random() < p:
                arestas[(u, v)] = rng.randint(1, 100)
    return vertices, arestas


def cronometrar(funcao, reps):
    """Executa ``funcao()`` ``reps`` vezes e devolve a mediana dos tempos (s)."""
    tempos = []
    for _ in range(reps):
        t0 = time.perf_counter()
        funcao()
        tempos.append(time.perf_counter() - t0)
    return statistics.median(tempos)


def executar(reps, semente, usar_numpy):
    """Roda todas as combinações (n, p). Devolve ``{(n, p): {...}}``."""
    resultados = {}
    for n in NS:
        for p in PS:
            vertices, arestas = gerar_grafo(n, p, semente + n)
            W = matriz_pesos(vertices, arestas)
            adj = lista_adjacencia(vertices, arestas)

            # verificação de corretude (fora da medição de tempo)
            D, _ = floyd_warshall(W)
            if not matrizes_iguais(D, dijkstra_todos(adj)):
                sys.exit(f"ERRO: matrizes diferentes para n={n}, p={p}")

            linha = {
                "m": len(arestas),
                "fw": cronometrar(lambda: floyd_warshall(W), reps),
                "dij": cronometrar(lambda: dijkstra_todos(adj), reps),
            }
            if usar_numpy:
                if not matrizes_iguais(D, floyd_warshall_numpy(W)):
                    sys.exit(f"ERRO: numpy difere para n={n}, p={p}")
                linha["np"] = cronometrar(lambda: floyd_warshall_numpy(W), reps)
            resultados[(n, p)] = linha
            print(f"  n={n:<4} p={p:<5} pronto", file=sys.stderr)
    return resultados


def imprimir_tabela(resultados, usar_numpy):
    """Tabela em Markdown com os tempos medianos em milissegundos."""
    cab = "| n | p | arestas | Floyd-Warshall (ms) | Dijkstra x n (ms) |"
    sep = "|--:|--:|--:|--:|--:|"
    if usar_numpy:
        cab += " FW numpy (ms) |"
        sep += "--:|"
    print(cab)
    print(sep)
    for (n, p), r in resultados.items():
        linha = f"| {n} | {p:g} | {r['m']} | {r['fw'] * 1e3:.1f} | {r['dij'] * 1e3:.1f} |"
        if usar_numpy:
            linha += f" {r['np'] * 1e3:.2f} |"
        print(linha)


def desenhar_grafico(resultados, usar_numpy, arquivo):
    """Tempo x densidade: uma curva por algoritmo e por n."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cores = {50: "tab:blue", 100: "tab:orange", 200: "tab:green"}
    fig, ax = plt.subplots(figsize=(8, 7))
    for n in NS:
        xs = list(PS)
        ax.plot(xs, [resultados[(n, p)]["fw"] for p in xs], "o-",
                color=cores[n], label=f"Floyd-Warshall, n={n}")
        ax.plot(xs, [resultados[(n, p)]["dij"] for p in xs], "s--",
                color=cores[n], label=f"Dijkstra x n, n={n}")
        if usar_numpy:
            ax.plot(xs, [resultados[(n, p)]["np"] for p in xs], "^:",
                    color=cores[n], alpha=0.7, label=f"FW numpy, n={n}")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(list(PS))
    ax.set_xticklabels([f"{p:g}" for p in PS])
    ax.set_xlabel("densidade p (escala log)")
    ax.set_ylabel("tempo mediano (s, escala log)")
    ax.set_title("Todos os pares: Floyd-Warshall x Dijkstra a partir de cada vértice")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.12))
    fig.tight_layout()
    fig.savefig(arquivo, dpi=150)
    print(f"Gráfico salvo em {arquivo}", file=sys.stderr)


def main():
    ap = argparse.ArgumentParser(description="Comparação experimental FW x Dijkstra.")
    ap.add_argument("--reps", type=int, default=5, help="repetições por medição (>= 3)")
    ap.add_argument("--semente", type=int, default=2026, help="semente base")
    ap.add_argument("--sem-numpy", action="store_true", help="não mede a versão numpy")
    ap.add_argument("--saida", default="grafico.png", help="arquivo do gráfico")
    args = ap.parse_args()
    if args.reps < 3:
        ap.error("--reps deve ser pelo menos 3")

    usar_numpy = not args.sem_numpy
    if usar_numpy:
        try:
            import numpy  # noqa: F401
        except ImportError:
            print("numpy não encontrado: a versão vetorizada será ignorada.", file=sys.stderr)
            usar_numpy = False

    resultados = executar(args.reps, args.semente, usar_numpy)
    print()
    imprimir_tabela(resultados, usar_numpy)
    desenhar_grafico(resultados, usar_numpy, args.saida)


if __name__ == "__main__":
    main()
