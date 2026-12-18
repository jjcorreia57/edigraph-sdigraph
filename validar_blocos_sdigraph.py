"""Verificacao de consistencia dos Blocos I e II do S-Digraph."""

import edigraph_sdigraph as d
from itertools import permutations
from pprint import pprint

print("Digraph:", d.__version__)

catalogo = {}

for bloco, cadeias in d.relacoes_sdigraph.items():
    for cadeia in cadeias:
        for op in cadeia["operacoes"]:
            assert op not in catalogo
            catalogo[op] = cadeia["resultado"]

positivas = {
    op for op in catalogo if not op[1].startswith("-")
}

negativas = {
    op for op in catalogo if op[1].startswith("-")
}

efetivas = set()
ocorrencias = 0

for f in d.vertices["entropia"]:
    if f == "zero":
        continue

    naturais, _ = d.montar_regras("entropia", f)

    for x, y in permutations(naturais, 2):
        p = d.preparar_derivacao_sucessiva(
            "entropia", f, x, y
        )

        op = (y, p["intermediaria_formatada"])
        efetivas.add(op)
        ocorrencias += 1

        r = d.determinar_variavel_indicada_geometricamente(p)
        assert catalogo[op] == r["variavel_indicada_geometricamente"]

resultado = d.validar_relacoes_sdigraph()

pprint(resultado, sort_dicts=False)

assert len(positivas) == 24
assert len(negativas) == 12
assert len(catalogo) == 36
assert len(efetivas) == 24
assert ocorrencias == 42

assert negativas == {
    op for op in efetivas if op[1].startswith("-")
}

assert efetivas <= catalogo.keys()
assert resultado["validacao_global"]

print("\nBloco I:", len(positivas))
print("Bloco II:", len(negativas))
print("Formas operacionais efetivas:", len(efetivas))
print("Sequencias ordenadas verificadas:", ocorrencias)
print("VERIFICACAO CONCLUIDA: SUCESSO")
print("Nota: verificacao de consistencia interna,")
print("nao uma validacao termodinamica independente.")
