# -*- coding: utf-8 -*-
"""Verificacao analitica externa das leituras de primeira ordem e relacoes
 de Maxwell reconstruidas, nos 14 vertices nao nulos dos Digraphs.
Requer SymPy e edigraph_sdigraph.py na mesma pasta.
Nao verifica o significado fisico das extremidades geometricas.
"""
import importlib.util
from pathlib import Path
from itertools import combinations
import sys
import sympy as sp

arquivo = Path(__file__).with_name('edigraph_sdigraph.py')
spec = importlib.util.spec_from_file_location('digraph_teste', arquivo)
modulo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(modulo)

# Coordenadas auxiliares independentes: t, q, N.
# t = ln(3*k_B*T/(2*A)), q = ln(V/N), em unidades de referencia fixas.
# A partir de U = A*N^(5/3)*V^(-2/3)*exp(2*S/(3*N*k_B)):
t, q = sp.symbols('t q', real=True)
A, k, N = sp.symbols('A k_B N', positive=True)
r = sp.Rational
U = A*N*sp.exp(t)
S = N*k*(r(3,2)*t+q)
V = N*sp.exp(q)
T = 2*A*sp.exp(t)/(3*k)
P = 2*A*sp.exp(t-q)/3
mu = A*sp.exp(t)*(r(5,3)-t-r(2,3)*q)
beta = 1/T
p = P/T
m = mu/T
fisica = {'U':U, 'S':S, 'V':V, 'N':N, 'T':T, 'P':P, 'mu':mu,
          '1/T':beta, 'P/T':p, 'mu/T':m}

# Potenciais e cartas naturais de referencia: definidos por transformacoes
# de Legendre, sem consultar vertices, eixos ou regras do programa testado.
casos = {
 'energia': [
    ('U', U, ('S','V','N')),
    ('F', U-T*S, ('T','V','N')),
    ('H', U+P*V, ('S','P','N')),
    ('I', U-mu*N, ('S','V','mu')),
    ('G', U-T*S+P*V, ('T','P','N')),
    ('Omega', U-T*S-mu*N, ('T','V','mu')),
    ('Gamma', U+P*V-mu*N, ('S','P','mu'))],
 'entropia': [
    ('S', S, ('U','V','N')),
    ('psi', S-beta*U, ('1/T','V','N')),
    ('varphi', S-p*V, ('U','P/T','N')),
    ('phi', S+m*N, ('U','V','mu/T')),
    ('psi_linha', S-beta*U-p*V, ('1/T','P/T','N')),
    ('F_script', S-beta*U+m*N, ('1/T','V','mu/T')),
    ('H_script', S-p*V+m*N, ('U','P/T','mu/T'))]}

# Diferenciacao por mudanca local de coordenadas: d g/d x_i = grad(g) J^-1 e_i.
# A inversa do Jacobiano e calculada simbolicamente por SymPy.
# Valido apenas onde det(J) != 0. Nao utiliza a geometria dos Digraphs.
params = (t,q,N)
def grad(g):
    return sp.Matrix([sp.diff(g,z) for z in params])
def clean(g):
    return sp.factor(sp.cancel(sp.expand(g)))
def zero(g):
    return clean(g) == 0 or sp.simplify(g) == 0

def verificar(nome, potencial, naturais, rep):
    linhas = [grad(fisica[x]) for x in naturais]
    J = sp.Matrix.vstack(*(g.T for g in linhas))
    det = clean(J.det())
    if zero(det):
        raise ValueError(f'Carta singular identicamente: {rep}/{nome}')
    inversa = J.adjugate().applyfunc(lambda g: clean(g/det))
    cols = [inversa[:,i] for i in range(3)]
    def deriv(g,i):
        return clean(grad(g).dot(cols[i]))
    ref = [deriv(potencial,i) for i in range(3)]
    obt = []
    n1=n2=0
    falhas=[]
    for i,x in enumerate(naturais):
        saida=modulo.calcular_derivada(rep,nome,x)
        valor=saida['sinal_resultado']*fisica[saida['variavel_indicada_geometricamente']]
        obt.append(valor)
        ok=zero(valor-ref[i]) and set(saida['constantes'])==set(naturais)-{x}
        n1+=int(ok)
        if not ok: falhas.append((rep,nome,x))
    for i,j in combinations(range(3),2):
        ab,ba=deriv(obt[i],j),deriv(obt[j],i)
        ref_ab,ref_ba=deriv(ref[i],j),deriv(ref[j],i)
        ok=all(zero(g) for g in (ab-ref_ab,ba-ref_ba,ref_ab-ref_ba,ab-ba))
        n2+=int(ok)
        if not ok: falhas.append((rep,nome,naturais[i],naturais[j]))
    print(f'{nome:12s} | primeira ordem: {n1}/3 | pares de Maxwell: {n2}/3',flush=True)
    print(f'  det(J) = {det}',flush=True)
    return n1,n2,falhas

def main():
    print(f'Python {sys.version.split()[0]}; SymPy {sp.__version__}; Digraph {modulo.__version__}')
    print('Verificacao simbolica do gas ideal monoatomico; somente onde det(J) != 0.')
    assert zero(U-T*S+P*V-mu*N)
    assert zero(S-beta*U-p*V+m*N)
    print('Potenciais nulos: identidades de Euler confirmadas; excluidos das derivacoes.')
    falhas=[]
    for rep, lista in casos.items():
        print(f'\n=== {rep} ===',flush=True)
        a=b=0
        for nome,potencial,naturais in lista:
            i,j,f=verificar(nome,potencial,naturais,rep)
            a+=i; b+=j; falhas.extend(f)
        print(f'TOTAL {rep}: primeira ordem {a}/21; pares de Maxwell {b}/21')
    print(f'\nFalhas: {falhas}')
    print('Nota: testa as leituras de primeira ordem e as relacoes analiticas reconstruidas delas; nao testa um significado termodinamico para as extremidades geometricas.')
    return int(bool(falhas))

if __name__=='__main__':
    raise SystemExit(main())
