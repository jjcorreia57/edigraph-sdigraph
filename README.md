# E-Digraph / S-Digraph

Implementação em Python das regras geométricas utilizadas nos E-Digraph e S-Digraph.

## Entrada

O programa usa uma única função pública:

```python
calcular_derivada(representacao, funcao, variavel)
```

Ela recebe **exatamente três strings**.

### 1. Representação

- `"energia"` — E-Digraph
- `"entropia"` — S-Digraph

### 2. Função inicial

Nome da função no vértice de partida, por exemplo:

- `"U"`
- `"G"`
- `"S"`
- `"psi"`

### 3. Variável ou rota de derivação

Primeira derivada:

```python
"V"
```

Derivada sucessiva:

```python
"V,S"
```

Também pode ser escrita como:

```python
"V -> S"
```

Uma variável intermediária com sinal pode ser fornecida explicitamente:

```python
"-P,S"
```

## Saída

A função retorna um dicionário com:

- `variavel_indicada_geometricamente`
- `sinal_resultado`
- `lado_resultante`
- `houve_inversao`
- `constantes`
- `resultado_formatado`

## Exemplos

### Primeira derivada

```python
from edigraph_sdigraph import calcular_derivada

resultado = calcular_derivada(
    "entropia",
    "varphi",
    "P/T",
)

print(resultado)
```

Resultado:

```python
{
    'variavel_indicada_geometricamente': 'V',
    'sinal_resultado': -1,
    'lado_resultante': 'ponto',
    'houve_inversao': False,
    'constantes': ['U', 'N'],
    'resultado_formatado': '-V'
}
```

### Derivada sucessiva

```python
resultado = calcular_derivada(
    "energia",
    "U",
    "V,S",
)
```

O programa calcula primeiro a derivada em relação a `V`, conserva a variável
intermediária e seu sinal, e então usa a orientação tridimensional e a Regra
da Mão Direita para selecionar a extremidade final do eixo remanescente.

## Executar pelo terminal

A interface de linha de comando usa os mesmos três textos:

```bash
python edigraph_sdigraph.py energia U V
```

ou:

```bash
python edigraph_sdigraph.py energia U "V,S"
```

## Observação sobre derivadas sucessivas

A implementação geométrica identifica a **variável localizada na extremidade
selecionada do eixo remanescente**. Isso não é o cálculo do valor analítico da
segunda derivada. O sinal da variável intermediária é usado para decidir se a
extremidade inicialmente indicada pela Regra da Mão Direita deve ser mantida
ou invertida.
