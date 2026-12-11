"""Teste analítico externo da leitura de derivadas de primeira ordem.
Não interpreta a extremidade geométrica como derivada de segunda ordem.
Requer SymPy e edigraph_sdigraph.py na mesma pasta.
"""
from itertools import combinations
import sympy as sp
import importlib.util
from pathlib import Path

arquivo = Path(__file__).with_name("edigraph_sdigraph.py")
spec = importlib.util.spec_from_file_location("digraph_teste", arquivo)
modulo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(modulo)
calcular_derivada = modulo.calcular_derivada

A, k, N, V, u = sp.symbols("A k_B N V U", positive=True)
s = sp.Symbol("S", real=True)
r = sp.Rational
U = A*N**r(5,3)*V**r(-2,3)*sp.exp(2*s/(3*N*k))
Q = u*V**r(2,3)/(A*N**r(5,3))
S = r(3,2)*N*k*sp.log(Q)

# Expressões físicas de referência, independentes dos dados do Digraph.
referencias = [
    ("energia", "U", U, {"S":s,"V":V,"N":N},
     {"T":2*U/(3*N*k), "P":2*U/(3*V),
      "mu":U/(3*N)*(5-2*s/(N*k))}),
    ("entropia", "S", S, {"U":u,"V":V,"N":N},
     {"1/T":3*N*k/(2*u), "P/T":N*k/V,
      "mu/T":r(5,2)*k-r(3,2)*k*sp.log(Q)}),
]

def zero(expr):
    return sp.simplify(sp.expand_log(expr, force=True)) == 0

falhas = []
for rep, nome, potencial, naturais, fisica in referencias:
    print(f"\n=== {rep}: {nome} ===")
    intermediarias = {}
    n1 = n2 = 0
    for x, simbolo in naturais.items():
        saida = calcular_derivada(rep, nome, x)
        rotulo = saida['variavel_indicada_geometricamente']
        sinal = saida['sinal_resultado']
        valor = sinal*fisica[rotulo]
        intermediarias[x] = valor
        ok = zero(valor-sp.diff(potencial, simbolo)) and set(saida['constantes']) == set(naturais)-{x}
        n1 += ok
        print(f"d({nome})/d({x}): {saida['resultado_formatado']} -> {'OK' if ok else 'FALHA'}")
        if not ok: falhas.append((rep,x))
    for a,b in combinations(naturais,2):
        ab = sp.diff(intermediarias[a], naturais[b])
        ba = sp.diff(intermediarias[b], naturais[a])
        direto = sp.diff(potencial, naturais[a], naturais[b])
        ok = zero(ab-direto) and zero(ba-direto) and zero(ab-ba)
        n2 += ok
        print(f"Maxwell ({a},{b}): {'OK' if ok else 'FALHA'}")
        if not ok: falhas.append((rep,a,b))
    print(f"Primeira ordem: {n1}/3; pares de Maxwell: {n2}/3")
print(f"\nFalhas: {falhas}")
print("Nota: verifica as leituras de primeira ordem e as relações analíticas reconstruídas delas; não valida um significado termodinâmico para as extremidades geométricas.")
raise SystemExit(bool(falhas))
