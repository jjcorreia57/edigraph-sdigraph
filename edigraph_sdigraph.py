# -*- coding: utf-8 -*-
"""
Implementação computacional dos E-Digraph e S-Digraph.

Autor: Jornandes Jesús Correia
ORCID: 0000-0002-0035-2300

Interface pública
-----------------
A função ``calcular_derivada`` recebe exatamente três strings:

    calcular_derivada(representacao, funcao, variavel)

representacao:
    "energia"  -> E-Digraph
    "entropia" -> S-Digraph

funcao:
    Função termodinâmica localizada no vértice inicial, por exemplo
    "U", "G", "S" ou "psi".

variavel:
    Primeira derivada:
        "V"
        "T"
        "1/T"

    Derivada sucessiva:
        "V,S"
        "V -> S"

    Também é possível fornecer explicitamente uma variável
    intermediária com sinal:
        "-P,S"

Observação importante
---------------------
Nas derivadas sucessivas, o algoritmo geométrico original não calcula
o valor analítico da segunda derivada. A Regra da Mão Direita, combinada
com o sinal da variável intermediária, seleciona a extremidade do eixo
remanescente e, portanto, a variável indicada geometricamente.

Por isso, no resultado de uma derivada sucessiva, ``sinal_resultado`` é
+1 para a variável geométrica selecionada: um sinal intermediário negativo
já foi incorporado por meio da inversão entre os lados "ponto" e "cruz".
Isso não deve ser interpretado como o sinal analítico da derivada cruzada.
"""
__version__ = "1.0.2"

vertices = {'energia': {'U': (0, 0, 0), 'F': (1, 0, 0), 'H': (0, 1, 0), 'I': (0, 0, 1), 'G': (1, 1, 0), 'Omega': (1, 0, 1), 'Gamma': (0, 1, 1), 'zero': (1, 1, 1)}, 'entropia': {'S': (0, 0, 0), 'psi': (1, 0, 0), 'varphi': (0, 1, 0), 'phi': (0, 0, 1), 'psi_linha': (1, 1, 0), 'F_script': (1, 0, 1), 'H_script': (0, 1, 1), 'zero': (1, 1, 1)}}
eixos = {'energia': [{0: ('S', '+', 'T'), 1: ('T', '-', 'S')}, {0: ('V', '-', 'P'), 1: ('P', '+', 'V')}, {0: ('N', '+', 'mu'), 1: ('mu', '-', 'N')}], 'entropia': [{0: ('U', '+', '1/T'), 1: ('1/T', '-', 'U')}, {0: ('V', '+', 'P/T'), 1: ('P/T', '-', 'V')}, {0: ('N', '-', 'mu/T'), 1: ('mu/T', '+', 'N')}]}

def montar_regras(representacao, funcao):
    if representacao not in vertices:
        raise ValueError('Representacao desconhecida.')
    if funcao not in vertices[representacao]:
        raise ValueError('Funcao desconhecida.')
    coordenada = vertices[representacao][funcao]
    naturais = []
    regras = {}
    for numero_do_eixo, bit in enumerate(coordenada):
        dados = eixos[representacao][numero_do_eixo][bit]
        natural, sinal, conjugada = dados
        naturais.append(natural)
        regras[natural] = (sinal, conjugada)
    return (naturais, regras)

def derivar(representacao, funcao, variavel):
    if funcao == 'zero':
        raise ValueError('O Potencial Nulo requer tratamento separado.')
    naturais, regras = montar_regras(representacao, funcao)
    if variavel not in regras:
        raise ValueError('A variavel escolhida nao e natural da funcao.')
    sinal, conjugada = regras[variavel]
    constantes = [x for x in naturais if x != variavel]
    sinal_numerico = 1 if sinal == '+' else -1
    if sinal_numerico == 1:
        resultado = conjugada
    else:
        resultado = '-' + conjugada
    return {'funcao': funcao, 'variavel': variavel, 'constantes': constantes, 'sinal_resultado': sinal_numerico, 'variavel_resultado': conjugada, 'resultado': resultado}

def preparar_derivacao_sucessiva(representacao, funcao, primeira_variavel, segunda_variavel):
    naturais, _ = montar_regras(representacao, funcao)
    if primeira_variavel not in naturais:
        raise ValueError('A primeira variavel escolhida nao e natural da funcao.')
    if segunda_variavel not in naturais:
        raise ValueError('A segunda variavel escolhida nao e natural da funcao.')
    if primeira_variavel == segunda_variavel:
        raise ValueError('As duas variaveis de derivacao devem ser distintas.')
    primeira_derivacao = derivar(representacao, funcao, primeira_variavel)
    constantes = [x for x in naturais if x != primeira_variavel and x != segunda_variavel]
    if len(constantes) != 1:
        raise RuntimeError('Nao foi possivel identificar a variavel mantida constante.')
    return {'representacao': representacao, 'funcao': funcao, 'primeira_variavel': primeira_variavel, 'segunda_variavel': segunda_variavel, 'variavel_constante': constantes[0], 'sinal_intermediaria': primeira_derivacao['sinal_resultado'], 'variavel_intermediaria': primeira_derivacao['variavel_resultado'], 'intermediaria_formatada': primeira_derivacao['resultado']}
base_cartesiana = {0: (1, 0, 0), 1: (0, 1, 0), 2: (0, 0, 1)}

def produto_vetorial(vetor_a, vetor_b):
    ax, ay, az = vetor_a
    bx, by, bz = vetor_b
    return (ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx)

def orientar_par_de_eixos(eixo_primeiro, eixo_segundo):
    eixos_validos = (0, 1, 2)
    if eixo_primeiro not in eixos_validos:
        raise ValueError('O primeiro eixo deve ser 0, 1 ou 2.')
    if eixo_segundo not in eixos_validos:
        raise ValueError('O segundo eixo deve ser 0, 1 ou 2.')
    if eixo_primeiro == eixo_segundo:
        raise ValueError('O produto vetorial exige dois eixos distintos.')
    vetor_primeiro = base_cartesiana[eixo_primeiro]
    vetor_segundo = base_cartesiana[eixo_segundo]
    vetor_resultante = produto_vetorial(vetor_primeiro, vetor_segundo)
    componentes_nao_nulas = [indice for indice, componente in enumerate(vetor_resultante) if componente != 0]
    if len(componentes_nao_nulas) != 1:
        raise RuntimeError('O produto vetorial nao produziu um unico eixo remanescente.')
    eixo_remanescente = componentes_nao_nulas[0]
    sinal_geometrico = vetor_resultante[eixo_remanescente]
    return {'eixo_primeiro': eixo_primeiro, 'eixo_segundo': eixo_segundo, 'eixo_remanescente': eixo_remanescente, 'vetor_resultante': vetor_resultante, 'sinal_geometrico': sinal_geometrico}

def localizar_eixo(representacao, variavel):
    if representacao not in eixos:
        raise ValueError('Representacao desconhecida.')
    for numero_do_eixo, extremidades in enumerate(eixos[representacao]):
        variaveis_do_eixo = {dados[0] for dados in extremidades.values()}
        if variavel in variaveis_do_eixo:
            return numero_do_eixo
    raise ValueError('A variavel nao pertence a nenhum eixo coordenado.')

def identificar_eixo_remanescente(preparacao):
    representacao = preparacao['representacao']
    eixo_intermediaria = localizar_eixo(representacao, preparacao['variavel_intermediaria'])
    eixo_segunda_variavel = localizar_eixo(representacao, preparacao['segunda_variavel'])
    eixos_utilizados = {eixo_intermediaria, eixo_segunda_variavel}
    eixos_remanescentes = [eixo for eixo in (0, 1, 2) if eixo not in eixos_utilizados]
    if len(eixos_remanescentes) != 1:
        raise RuntimeError('Nao foi possivel identificar um unico eixo remanescente.')
    return {'eixo_intermediaria': eixo_intermediaria, 'eixo_segunda_variavel': eixo_segunda_variavel, 'eixo_remanescente': eixos_remanescentes[0]}

def diagnosticar_orientacao_dos_eixos(preparacao):
    representacao = preparacao['representacao']
    dados_dos_eixos = identificar_eixo_remanescente(preparacao)
    eixo_intermediaria = dados_dos_eixos['eixo_intermediaria']
    eixo_segunda_variavel = dados_dos_eixos['eixo_segunda_variavel']
    eixo_por_exclusao = dados_dos_eixos['eixo_remanescente']
    orientacao_cartesiana = orientar_par_de_eixos(eixo_intermediaria, eixo_segunda_variavel)
    eixo_por_produto_cartesiano = orientacao_cartesiana['eixo_remanescente']
    if eixo_por_exclusao != eixo_por_produto_cartesiano:
        raise RuntimeError('A exclusao e o produto vetorial produziram eixos diferentes.')
    seta_intermediaria = obter_vetor_seta_coordenada(representacao, eixo_intermediaria)
    seta_segunda_variavel = obter_vetor_seta_coordenada(representacao, eixo_segunda_variavel)
    seta_eixo_remanescente = obter_vetor_seta_coordenada(representacao, eixo_por_exclusao)
    posicao_intermediaria = obter_vetor_posicional_da_variavel(representacao, preparacao['variavel_intermediaria'])
    posicao_segunda_variavel = obter_vetor_posicional_da_variavel(representacao, preparacao['segunda_variavel'])
    if posicao_intermediaria['eixo'] != eixo_intermediaria:
        raise RuntimeError('O vetor posicional da variavel intermediaria pertence ao eixo errado.')
    if posicao_segunda_variavel['eixo'] != eixo_segunda_variavel:
        raise RuntimeError('O vetor posicional da segunda variavel pertence ao eixo errado.')
    vetor_resultante_posicional = produto_vetorial(posicao_intermediaria['vetor_posicional'], posicao_segunda_variavel['vetor_posicional'])
    componentes_nao_nulas = [indice for indice, componente in enumerate(vetor_resultante_posicional) if componente != 0]
    if len(componentes_nao_nulas) != 1:
        raise RuntimeError('O produto dos vetores posicionais nao produziu um unico eixo.')
    eixo_resultante_posicional = componentes_nao_nulas[0]
    if eixo_resultante_posicional != eixo_por_exclusao:
        raise RuntimeError('O produto dos vetores posicionais nao coincide com o eixo remanescente.')
    vetor_seta_remanescente = seta_eixo_remanescente['vetor_orientado']
    vetor_oposto = tuple((-componente for componente in vetor_seta_remanescente))
    if vetor_resultante_posicional == vetor_seta_remanescente:
        sinal_geometrico_digraph = 1
    elif vetor_resultante_posicional == vetor_oposto:
        sinal_geometrico_digraph = -1
    else:
        raise RuntimeError('Nao foi possivel comparar as orientacoes dos vetores.')
    return {'eixo_intermediaria': eixo_intermediaria, 'eixo_segunda_variavel': eixo_segunda_variavel, 'eixo_remanescente': eixo_por_exclusao, 'vetor_resultante': orientacao_cartesiana['vetor_resultante'], 'sinal_geometrico_cartesiano': orientacao_cartesiana['sinal_geometrico'], 'vetor_seta_intermediaria': seta_intermediaria['vetor_orientado'], 'vetor_seta_segunda_variavel': seta_segunda_variavel['vetor_orientado'], 'vetor_posicional_intermediaria': posicao_intermediaria['vetor_posicional'], 'vetor_posicional_segunda_variavel': posicao_segunda_variavel['vetor_posicional'], 'vetor_resultante_orientado': vetor_resultante_posicional, 'vetor_seta_eixo_remanescente': vetor_seta_remanescente, 'sinal_geometrico_digraph': sinal_geometrico_digraph}

def identificar_lado_indicado_pela_regra(sinal_geometrico_digraph):
    if sinal_geometrico_digraph not in (-1, 1):
        raise ValueError('O sinal geometrico do Digraph deve ser -1 ou 1.')
    if sinal_geometrico_digraph == 1:
        lado_indicado = 'ponto'
    else:
        lado_indicado = 'cruz'
    return {'sinal_geometrico_digraph': sinal_geometrico_digraph, 'lado_indicado_pela_regra': lado_indicado}

def determinar_variavel_indicada_geometricamente(preparacao):
    orientacao_dos_eixos = diagnosticar_orientacao_dos_eixos(preparacao)
    identificacao_do_lado = identificar_lado_indicado_pela_regra(orientacao_dos_eixos['sinal_geometrico_digraph'])
    extremidades = identificar_extremidades_eixo_remanescente(preparacao)
    lado_inicial = identificacao_do_lado['lado_indicado_pela_regra']
    sinal_intermediaria = preparacao['sinal_intermediaria']
    if sinal_intermediaria == 1:
        lado_resultante = lado_inicial
        houve_inversao = False
    elif sinal_intermediaria == -1:
        if lado_inicial == 'cruz':
            lado_resultante = 'ponto'
        elif lado_inicial == 'ponto':
            lado_resultante = 'cruz'
        else:
            raise RuntimeError("O lado inicial deve ser 'cruz' ou 'ponto'.")
        houve_inversao = True
    else:
        raise ValueError('O sinal da variavel intermediaria deve ser -1 ou 1.')
    if lado_resultante == 'cruz':
        variavel_indicada = extremidades['extremidade_cruz']
    elif lado_resultante == 'ponto':
        variavel_indicada = extremidades['extremidade_ponto']
    else:
        raise RuntimeError("O lado resultante deve ser 'cruz' ou 'ponto'.")
    return {'eixo_remanescente': extremidades['eixo_remanescente'], 'lado_indicado_pela_regra': lado_inicial, 'sinal_intermediaria': sinal_intermediaria, 'houve_inversao': houve_inversao, 'lado_resultante': lado_resultante, 'variavel_indicada_geometricamente': variavel_indicada, 'sinal_geometrico_digraph': orientacao_dos_eixos['sinal_geometrico_digraph'], 'resultado_formatado': variavel_indicada}

def localizar_extremidade(representacao, variavel):
    if representacao not in eixos:
        raise ValueError('Representacao desconhecida.')
    for numero_do_eixo, extremidades in enumerate(eixos[representacao]):
        for valor_binario, dados in extremidades.items():
            variavel_do_eixo = dados[0]
            if variavel == variavel_do_eixo:
                return {'eixo': numero_do_eixo, 'extremidade_binaria': valor_binario}
    raise ValueError('A variavel nao pertence a nenhum eixo coordenado.')
orientacoes = {'energia': [{'cruz': 1, 'ponto': 0}, {'cruz': 0, 'ponto': 1}, {'cruz': 1, 'ponto': 0}], 'entropia': [{'cruz': 1, 'ponto': 0}, {'cruz': 1, 'ponto': 0}, {'cruz': 0, 'ponto': 1}]}

def obter_vetor_seta_coordenada(representacao, numero_do_eixo):
    if representacao not in orientacoes:
        raise ValueError('Representacao desconhecida.')
    if numero_do_eixo not in (0, 1, 2):
        raise ValueError('O numero do eixo deve ser 0, 1 ou 2.')
    orientacao = orientacoes[representacao][numero_do_eixo]
    extremidade_cruz = orientacao['cruz']
    extremidade_ponto = orientacao['ponto']
    sentido_binario = extremidade_ponto - extremidade_cruz
    if sentido_binario not in (-1, 1):
        raise RuntimeError('A orientacao do eixo deve ligar extremidades binárias distintas.')
    vetor_base = base_cartesiana[numero_do_eixo]
    vetor_orientado = tuple((sentido_binario * componente for componente in vetor_base))
    return {'representacao': representacao, 'eixo': numero_do_eixo, 'extremidade_cruz': extremidade_cruz, 'extremidade_ponto': extremidade_ponto, 'sentido_binario': sentido_binario, 'vetor_orientado': vetor_orientado}

def identificar_lado(representacao, variavel):
    posicao = localizar_extremidade(representacao, variavel)
    numero_do_eixo = posicao['eixo']
    extremidade_binaria = posicao['extremidade_binaria']
    orientacao = orientacoes[representacao][numero_do_eixo]
    if extremidade_binaria == orientacao['cruz']:
        lado = 'cruz'
    elif extremidade_binaria == orientacao['ponto']:
        lado = 'ponto'
    else:
        raise RuntimeError('A extremidade nao corresponde a orientacao registrada.')
    return {'eixo': numero_do_eixo, 'extremidade_binaria': extremidade_binaria, 'lado': lado}

def obter_vetor_posicional_da_variavel(representacao, variavel):
    dados_do_lado = identificar_lado(representacao, variavel)
    numero_do_eixo = dados_do_lado['eixo']
    lado = dados_do_lado['lado']
    dados_da_seta = obter_vetor_seta_coordenada(representacao, numero_do_eixo)
    vetor_da_seta = dados_da_seta['vetor_orientado']
    if lado == 'ponto':
        fator_posicional = 1
    elif lado == 'cruz':
        fator_posicional = -1
    else:
        raise RuntimeError("O lado da variavel deve ser 'cruz' ou 'ponto'.")
    vetor_posicional = tuple((fator_posicional * componente for componente in vetor_da_seta))
    return {'representacao': representacao, 'variavel': variavel, 'eixo': numero_do_eixo, 'lado': lado, 'vetor_da_seta': vetor_da_seta, 'vetor_posicional': vetor_posicional}

def obter_extremidades_orientadas(representacao, numero_do_eixo):
    orientacao = orientacoes[representacao][numero_do_eixo]
    dados_do_eixo = eixos[representacao][numero_do_eixo]
    extremidade_cruz = orientacao['cruz']
    extremidade_ponto = orientacao['ponto']
    variavel_cruz = dados_do_eixo[extremidade_cruz][0]
    variavel_ponto = dados_do_eixo[extremidade_ponto][0]
    return {'variavel_cruz': variavel_cruz, 'variavel_ponto': variavel_ponto}

def identificar_extremidades_eixo_remanescente(preparacao):
    dados_dos_eixos = identificar_eixo_remanescente(preparacao)
    eixo_remanescente = dados_dos_eixos['eixo_remanescente']
    extremidades = obter_extremidades_orientadas(preparacao['representacao'], eixo_remanescente)
    return {'eixo_remanescente': eixo_remanescente, 'extremidade_cruz': extremidades['variavel_cruz'], 'extremidade_ponto': extremidades['variavel_ponto']}

def diagnosticar_derivacao_sucessiva(preparacao):
    representacao = preparacao['representacao']
    lado_intermediaria = identificar_lado(representacao, preparacao['variavel_intermediaria'])
    lado_segunda_variavel = identificar_lado(representacao, preparacao['segunda_variavel'])
    extremidades_remanescentes = identificar_extremidades_eixo_remanescente(preparacao)
    orientacao_dos_eixos = diagnosticar_orientacao_dos_eixos(preparacao)
    return {'representacao': representacao, 'funcao': preparacao['funcao'], 'primeira_variavel': preparacao['primeira_variavel'], 'segunda_variavel': preparacao['segunda_variavel'], 'variavel_constante': preparacao['variavel_constante'], 'sinal_intermediaria': preparacao['sinal_intermediaria'], 'variavel_intermediaria': preparacao['variavel_intermediaria'], 'intermediaria_formatada': preparacao['intermediaria_formatada'], 'eixo_intermediaria': lado_intermediaria['eixo'], 'lado_intermediaria': lado_intermediaria['lado'], 'eixo_segunda_variavel': lado_segunda_variavel['eixo'], 'lado_segunda_variavel': lado_segunda_variavel['lado'], 'eixo_remanescente': extremidades_remanescentes['eixo_remanescente'], 'vetor_resultante': orientacao_dos_eixos['vetor_resultante'], 'sinal_geometrico_cartesiano': orientacao_dos_eixos['sinal_geometrico_cartesiano'], 'vetor_seta_intermediaria': orientacao_dos_eixos['vetor_seta_intermediaria'], 'vetor_seta_segunda_variavel': orientacao_dos_eixos['vetor_seta_segunda_variavel'], 'vetor_posicional_intermediaria': orientacao_dos_eixos['vetor_posicional_intermediaria'], 'vetor_posicional_segunda_variavel': orientacao_dos_eixos['vetor_posicional_segunda_variavel'], 'vetor_resultante_orientado': orientacao_dos_eixos['vetor_resultante_orientado'], 'vetor_seta_eixo_remanescente': orientacao_dos_eixos['vetor_seta_eixo_remanescente'], 'sinal_geometrico_digraph': orientacao_dos_eixos['sinal_geometrico_digraph'], 'extremidade_cruz_eixo_remanescente': extremidades_remanescentes['extremidade_cruz'], 'extremidade_ponto_eixo_remanescente': extremidades_remanescentes['extremidade_ponto']}

def preparar_duas_ordens(representacao, funcao, variavel_a, variavel_b):
    if variavel_a == variavel_b:
        raise ValueError('As duas variaveis devem pertencer a eixos distintos.')
    ordem_a_entao_b = preparar_derivacao_sucessiva(representacao, funcao, variavel_a, variavel_b)
    ordem_b_entao_a = preparar_derivacao_sucessiva(representacao, funcao, variavel_b, variavel_a)
    return {'ordem_a_entao_b': ordem_a_entao_b, 'ordem_b_entao_a': ordem_b_entao_a}

def diagnosticar_duas_ordens(representacao, funcao, variavel_a, variavel_b):
    preparacoes = preparar_duas_ordens(representacao, funcao, variavel_a, variavel_b)
    return {'ordem_a_entao_b': diagnosticar_derivacao_sucessiva(preparacoes['ordem_a_entao_b']), 'ordem_b_entao_a': diagnosticar_derivacao_sucessiva(preparacoes['ordem_b_entao_a'])}

def validar_variaveis_duas_ordens(representacao, funcao, variavel_a, variavel_b, esperado_a_entao_b, esperado_b_entao_a):
    preparacoes = preparar_duas_ordens(representacao, funcao, variavel_a, variavel_b)
    resultado_a_entao_b = determinar_variavel_indicada_geometricamente(preparacoes['ordem_a_entao_b'])
    resultado_b_entao_a = determinar_variavel_indicada_geometricamente(preparacoes['ordem_b_entao_a'])
    obtido_a_entao_b = resultado_a_entao_b['variavel_indicada_geometricamente']
    obtido_b_entao_a = resultado_b_entao_a['variavel_indicada_geometricamente']
    confere_a_entao_b = obtido_a_entao_b == esperado_a_entao_b
    confere_b_entao_a = obtido_b_entao_a == esperado_b_entao_a
    return {'ordem_a_entao_b': {'esperado': esperado_a_entao_b, 'obtido': obtido_a_entao_b, 'confere': confere_a_entao_b}, 'ordem_b_entao_a': {'esperado': esperado_b_entao_a, 'obtido': obtido_b_entao_a, 'confere': confere_b_entao_a}, 'validacao_global': confere_a_entao_b and confere_b_entao_a}

def diagnosticar_pares_naturais(representacao, funcao):
    naturais, _ = montar_regras(representacao, funcao)
    if len(naturais) != 3:
        raise RuntimeError('A funcao deve possuir exatamente tres variaveis naturais.')
    pares = [(naturais[0], naturais[1]), (naturais[0], naturais[2]), (naturais[1], naturais[2])]
    diagnosticos = {}
    for numero_do_par, par in enumerate(pares, start=1):
        variavel_a, variavel_b = par
        diagnosticos['par_' + str(numero_do_par)] = {'variavel_a': variavel_a, 'variavel_b': variavel_b, 'duas_ordens': diagnosticar_duas_ordens(representacao, funcao, variavel_a, variavel_b)}
    return {'representacao': representacao, 'funcao': funcao, 'variaveis_naturais': naturais, 'numero_de_pares': len(pares), 'diagnosticos': diagnosticos}

def diagnosticar_representacao(representacao):
    if representacao not in vertices:
        raise ValueError('Representacao desconhecida.')
    funcoes = [funcao for funcao in vertices[representacao] if funcao != 'zero']
    diagnosticos_das_funcoes = {}
    for funcao in funcoes:
        diagnosticos_das_funcoes[funcao] = diagnosticar_pares_naturais(representacao, funcao)
    numero_total_de_pares = sum((diagnostico['numero_de_pares'] for diagnostico in diagnosticos_das_funcoes.values()))
    numero_total_de_sequencias = 2 * numero_total_de_pares
    return {'representacao': representacao, 'numero_de_funcoes': len(funcoes), 'funcoes': funcoes, 'funcoes_excluidas': ['zero'], 'numero_total_de_pares': numero_total_de_pares, 'numero_total_de_sequencias': numero_total_de_sequencias, 'diagnosticos': diagnosticos_das_funcoes}

def comparar_variaveis_duas_ordens(representacao, funcao, variavel_a, variavel_b):
    """Compara as duas ordens de derivação em variáveis naturais distintas.

    R_ba = -s_a*s_b*R_ab, onde R é a orientação geométrica final e
    s_a, s_b são os sinais algébricos das respectivas intermediárias.
    Esta relação não representa o valor ou o sinal analítico das derivadas.
    """
    preparacoes = preparar_duas_ordens(representacao, funcao, variavel_a, variavel_b)
    pa = preparacoes['ordem_a_entao_b']
    pb = preparacoes['ordem_b_entao_a']
    ra = determinar_variavel_indicada_geometricamente(pa)
    rb = determinar_variavel_indicada_geometricamente(pb)
    sa, sb = pa['sinal_intermediaria'], pb['sinal_intermediaria']
    fator = -sa * sb
    va = ra['variavel_indicada_geometricamente']
    vb = rb['variavel_indicada_geometricamente']
    vetor_a = obter_vetor_posicional_da_variavel(representacao, va)['vetor_posicional']
    vetor_b = obter_vetor_posicional_da_variavel(representacao, vb)['vetor_posicional']
    vetor_b_previsto = tuple(fator * c for c in vetor_a)
    eixo_comum = ra['eixo_remanescente'] == rb['eixo_remanescente']
    return {
        'representacao': representacao,
        'funcao': funcao,
        'variavel_a': variavel_a,
        'variavel_b': variavel_b,
        'ordem_a_entao_b': {
            'primeira_variavel': variavel_a, 'segunda_variavel': variavel_b,
            'variavel_intermediaria': pa['intermediaria_formatada'],
            'sinal_intermediaria': sa, 'houve_inversao': ra['houve_inversao'],
            'variavel_indicada': va, 'lado_resultante': ra['lado_resultante'],
            'vetor_resultante_final': vetor_a,
        },
        'ordem_b_entao_a': {
            'primeira_variavel': variavel_b, 'segunda_variavel': variavel_a,
            'variavel_intermediaria': pb['intermediaria_formatada'],
            'sinal_intermediaria': sb, 'houve_inversao': rb['houve_inversao'],
            'variavel_indicada': vb, 'lado_resultante': rb['lado_resultante'],
            'vetor_resultante_final': vetor_b,
        },
        'fator_geometrico': fator,
        'extremidades_previstas': 'iguais' if fator == 1 else 'opostas',
        'coincidencia_geometrica': va == vb,
        'vetor_ordem_inversa_previsto': vetor_b_previsto,
        'concordancia_com_previsao': eixo_comum and vetor_b == vetor_b_previsto,
    }


def verificar_ordens(representacao):
    """Verifica a relação de orientação em todos os pares naturais não nulos."""
    if representacao not in vertices:
        raise ValueError('Representacao desconhecida.')
    from itertools import combinations
    casos = [comparar_variaveis_duas_ordens(representacao, f, a, b)
             for f in vertices[representacao] if f != 'zero'
             for a, b in combinations(montar_regras(representacao, f)[0], 2)]
    iguais = sum(c['coincidencia_geometrica'] for c in casos)
    falhas = [c for c in casos if not c['concordancia_com_previsao']]
    return {'representacao': representacao, 'pares': len(casos),
            'mesma_extremidade': iguais, 'extremidades_distintas': len(casos) - iguais,
            'falhas_da_previsao': falhas, 'verificacao_global': not falhas}


def comparar_pares_da_funcao(representacao, funcao):
    naturais, _ = montar_regras(representacao, funcao)
    if len(naturais) != 3:
        raise RuntimeError('A funcao deve possuir exatamente tres variaveis naturais.')
    pares = [(naturais[0], naturais[1]), (naturais[0], naturais[2]), (naturais[1], naturais[2])]
    comparacoes = {}
    numero_de_coincidencias = 0
    for numero_do_par, par in enumerate(pares, start=1):
        variavel_a, variavel_b = par
        comparacao = comparar_variaveis_duas_ordens(representacao, funcao, variavel_a, variavel_b)
        nome_do_par = 'par_' + str(numero_do_par)
        comparacoes[nome_do_par] = comparacao
        if comparacao['coincidencia_geometrica']:
            numero_de_coincidencias += 1
    numero_de_divergencias = len(pares) - numero_de_coincidencias
    return {'representacao': representacao, 'funcao': funcao, 'variaveis_naturais': naturais, 'numero_de_pares': len(pares), 'numero_de_coincidencias': numero_de_coincidencias, 'numero_de_divergencias': numero_de_divergencias, 'coincidencia_global': numero_de_divergencias == 0, 'comparacoes': comparacoes}
relacoes_sdigraph = {'positivas': [{'resultado': 'N', 'operacoes': [('1/T', 'P/T'), ('V', '1/T'), ('U', 'V'), ('P/T', 'U')]}, {'resultado': 'mu/T', 'operacoes': [('P/T', '1/T'), ('U', 'P/T'), ('V', 'U'), ('1/T', 'V')]}, {'resultado': '1/T', 'operacoes': [('P/T', 'N'), ('mu/T', 'P/T'), ('V', 'mu/T'), ('N', 'V')]}, {'resultado': 'U', 'operacoes': [('N', 'P/T'), ('V', 'N'), ('mu/T', 'V'), ('P/T', 'mu/T')]}, {'resultado': 'V', 'operacoes': [('N', 'U'), ('1/T', 'N'), ('mu/T', '1/T'), ('U', 'mu/T')]}, {'resultado': 'P/T', 'operacoes': [('U', 'N'), ('mu/T', 'U'), ('1/T', 'mu/T'), ('N', '1/T')]}], 'negativas': [{'resultado': 'mu/T', 'operacoes': [('U', '-V'), ('P/T', '-U')]}, {'resultado': 'N', 'operacoes': [('1/T', '-V'), ('V', '-U')]}, {'resultado': 'U', 'operacoes': [('V', '-mu/T'), ('N', '-V')]}, {'resultado': '1/T', 'operacoes': [('mu/T', '-V'), ('P/T', '-mu/T')]}, {'resultado': 'P/T', 'operacoes': [('N', '-U'), ('U', '-mu/T')]}, {'resultado': 'V', 'operacoes': [('mu/T', '-U'), ('1/T', '-mu/T')]}]}

def contar_relacoes(bloco):
    return sum((len(cadeia['operacoes']) for cadeia in bloco))

def formatar_operador(variavel):
    if '/' in variavel:
        return f'({variavel})'
    return variavel

def formatar_operacao(operacao):
    variavel, grandeza = operacao
    return '\\partial/\\partial ' + formatar_operador(variavel) + '(' + grandeza + ')'

def formatar_cadeia(cadeia):
    operacoes_formatadas = [formatar_operacao(operacao) for operacao in cadeia['operacoes']]
    return ' \\sim_{S} '.join(operacoes_formatadas) + ' \\sim_{S} ' + cadeia['resultado']

def imprimir_bloco(nome_do_bloco):
    print(nome_do_bloco)
    for numero, cadeia in enumerate(relacoes_sdigraph[nome_do_bloco], start=1):
        print(numero, formatar_cadeia(cadeia))

def preparar_operacao_geometrica_sdigraph(operacao):
    variavel_operador, grandeza = operacao
    if grandeza.startswith('-'):
        sinal_intermediaria = -1
        variavel_intermediaria = grandeza[1:]
    else:
        sinal_intermediaria = 1
        variavel_intermediaria = grandeza
    return {'representacao': 'entropia', 'funcao': 'relacao_geometrica', 'primeira_variavel': None, 'segunda_variavel': variavel_operador, 'variavel_constante': None, 'sinal_intermediaria': sinal_intermediaria, 'variavel_intermediaria': variavel_intermediaria, 'intermediaria_formatada': grandeza}

def avaliar_operacao_sdigraph(operacao, resultado_esperado):
    preparacao = preparar_operacao_geometrica_sdigraph(operacao)
    indicacao = determinar_variavel_indicada_geometricamente(preparacao)
    resultado_geometrico = indicacao['variavel_indicada_geometricamente']
    return {'operador': operacao[0], 'grandeza': operacao[1], 'resultado_geometrico': resultado_geometrico, 'resultado_esperado': resultado_esperado, 'coincide': resultado_geometrico == resultado_esperado}

def validar_relacoes_sdigraph():
    numero_total = 0
    numero_de_coincidencias = 0
    divergencias = []
    for nome_do_bloco, cadeias in relacoes_sdigraph.items():
        for numero_da_cadeia, cadeia in enumerate(cadeias, start=1):
            resultado_esperado = cadeia['resultado']
            for numero_da_operacao, operacao in enumerate(cadeia['operacoes'], start=1):
                numero_total += 1
                teste = avaliar_operacao_sdigraph(operacao, resultado_esperado)
                if teste['coincide']:
                    numero_de_coincidencias += 1
                else:
                    divergencias.append({'bloco': nome_do_bloco, 'cadeia': numero_da_cadeia, 'operacao': numero_da_operacao, 'operador': teste['operador'], 'grandeza': teste['grandeza'], 'resultado_geometrico': teste['resultado_geometrico'], 'resultado_esperado': teste['resultado_esperado']})
    numero_de_divergencias = numero_total - numero_de_coincidencias
    return {'numero_total_de_relacoes': numero_total, 'numero_de_coincidencias': numero_de_coincidencias, 'numero_de_divergencias': numero_de_divergencias, 'validacao_global': numero_de_divergencias == 0, 'divergencias': divergencias}


def _exigir_string(nome, valor):
    if type(valor) is not str:
        raise TypeError(
            f"{nome} deve ser uma string; recebido {type(valor).__name__}."
        )

    valor = valor.strip()

    if not valor:
        raise ValueError(f"{nome} nao pode ser vazio.")

    return valor


def _retirar_sinal(variavel):
    """
    Separa o sinal textual de uma grandeza.

    Retorna:
        (sinal, grandeza_sem_sinal)

    Exemplos:
        "-P/T" -> (-1, "P/T")
        "+U"   -> ( 1, "U")
        "V"    -> ( 1, "V")
    """
    variavel = variavel.strip()

    if variavel.startswith("-"):
        return -1, variavel[1:].strip()

    if variavel.startswith("+"):
        return 1, variavel[1:].strip()

    return 1, variavel


def _separar_rota(variavel):
    """
    Converte a terceira string em uma rota de uma ou duas etapas.

    Formatos aceitos:
        "V"
        "V,S"
        "V -> S"
        "V → S"
    """
    texto = variavel.strip()

    for separador in ("->", "→", ";"):
        texto = texto.replace(separador, ",")

    partes = [parte.strip() for parte in texto.split(",")]

    if any(not parte for parte in partes):
        raise ValueError(
            "A rota de derivacao contem uma variavel vazia."
        )

    if len(partes) not in (1, 2):
        raise ValueError(
            "A terceira string deve conter uma variavel para a "
            "primeira derivada ou exatamente duas para a derivada sucessiva."
        )

    return partes


def _preparar_intermediaria_explicita(
    representacao,
    funcao,
    intermediaria_textual,
    segunda_variavel,
):
    """
    Monta a preparação geométrica quando a variável intermediária é
    fornecida explicitamente, por exemplo "-P,S".

    A função inicial continua sendo usada para identificar quais variáveis
    são naturais e qual delas permanece constante.
    """
    sinal_intermediaria, variavel_intermediaria = (
        _retirar_sinal(intermediaria_textual)
    )

    _, segunda_variavel_sem_sinal = _retirar_sinal(segunda_variavel)

    if segunda_variavel.startswith(("-", "+")):
        raise ValueError(
            "O sinal explicito e aceito para a variavel intermediaria. "
            "A segunda variavel de derivacao deve ser fornecida sem sinal."
        )

    naturais, regras = montar_regras(representacao, funcao)

    if segunda_variavel_sem_sinal not in naturais:
        raise ValueError(
            "Na derivacao sucessiva associada a uma funcao inicial, "
            "a segunda variavel deve ser natural da funcao."
        )

    eixo_intermediaria = localizar_eixo(
        representacao,
        variavel_intermediaria,
    )

    primeira_variavel = None

    for natural in naturais:
        if localizar_eixo(representacao, natural) == eixo_intermediaria:
            primeira_variavel = natural
            break

    if primeira_variavel is None:
        raise RuntimeError(
            "Nao foi possivel relacionar a variavel intermediaria "
            "a uma variavel natural da funcao."
        )

    sinal_esperado_textual, conjugada_esperada = regras[primeira_variavel]
    sinal_esperado = 1 if sinal_esperado_textual == "+" else -1

    if conjugada_esperada != variavel_intermediaria:
        raise ValueError(
            f"A variavel intermediaria {variavel_intermediaria!r} nao e "
            f"a conjugada produzida pela funcao {funcao!r} nesse eixo "
            f"(esperada: {conjugada_esperada!r})."
        )

    if sinal_intermediaria != sinal_esperado:
        intermediaria_esperada = (
            conjugada_esperada
            if sinal_esperado == 1
            else "-" + conjugada_esperada
        )
        raise ValueError(
            f"O sinal da variavel intermediaria esta incorreto para "
            f"a funcao {funcao!r} nesse eixo "
            f"(esperada: {intermediaria_esperada!r})."
        )

    if primeira_variavel == segunda_variavel_sem_sinal:
        raise ValueError(
            "As duas etapas da derivacao sucessiva devem usar eixos distintos."
        )

    constantes = [
        natural
        for natural in naturais
        if natural not in (primeira_variavel, segunda_variavel_sem_sinal)
    ]

    if len(constantes) != 1:
        raise RuntimeError(
            "Nao foi possivel identificar uma unica variavel constante."
        )

    return {
        "representacao": representacao,
        "funcao": funcao,
        "primeira_variavel": primeira_variavel,
        "segunda_variavel": segunda_variavel_sem_sinal,
        "variavel_constante": constantes[0],
        "sinal_intermediaria": sinal_intermediaria,
        "variavel_intermediaria": variavel_intermediaria,
        "intermediaria_formatada": (
            variavel_intermediaria
            if sinal_intermediaria == 1
            else "-" + variavel_intermediaria
        ),
    }


def _resultado_primeira_derivada(
    representacao,
    funcao,
    variavel,
):
    derivacao = derivar(
        representacao,
        funcao,
        variavel,
    )

    lado = identificar_lado(
        representacao,
        derivacao["variavel_resultado"],
    )

    return {
        "variavel_indicada_geometricamente":
            derivacao["variavel_resultado"],
        "sinal_resultado":
            derivacao["sinal_resultado"],
        "lado_resultante":
            lado["lado"],
        "houve_inversao":
            False,
        "constantes":
            derivacao["constantes"],
        "resultado_formatado":
            derivacao["resultado"],
    }


def _resultado_derivada_sucessiva(
    preparacao,
):
    indicacao = determinar_variavel_indicada_geometricamente(
        preparacao
    )

    variavel_resultado = indicacao[
        "variavel_indicada_geometricamente"
    ]

    # Na regra geométrica original, o sinal da variável intermediária
    # é usado para manter ou inverter a extremidade selecionada.
    # Depois dessa escolha, a saída geométrica é o rótulo positivo
    # localizado na extremidade final do eixo remanescente.
    sinal_resultado = 1

    return {
        "variavel_indicada_geometricamente":
            variavel_resultado,
        "sinal_resultado":
            sinal_resultado,
        "lado_resultante":
            indicacao["lado_resultante"],
        "houve_inversao":
            indicacao["houve_inversao"],
        "constantes":
            [preparacao["variavel_constante"]],
        "resultado_formatado":
            variavel_resultado,
    }


def calcular_derivada(
    representacao,
    funcao,
    variavel,
):
    """
    Executa uma derivada de primeira ordem ou uma derivação sucessiva.

    A função recebe EXATAMENTE três parâmetros textuais.

    Exemplos
    --------
    Primeira derivada:

        calcular_derivada("energia", "U", "V")

    Derivada sucessiva usando as duas variáveis naturais:

        calcular_derivada("energia", "U", "V,S")

    O mesmo usando seta:

        calcular_derivada("energia", "U", "V -> S")

    Variável intermediária explicitamente negativa:

        calcular_derivada("energia", "U", "-P,S")

    Retorno
    -------
    dict com exatamente os campos:

        variavel_indicada_geometricamente
        sinal_resultado
        lado_resultante
        houve_inversao
        constantes
        resultado_formatado
    """
    representacao = _exigir_string(
        "representacao",
        representacao,
    )
    funcao = _exigir_string(
        "funcao",
        funcao,
    )
    variavel = _exigir_string(
        "variavel",
        variavel,
    )

    if representacao not in ("energia", "entropia"):
        raise ValueError(
            'representacao deve ser exatamente "energia" ou "entropia".'
        )

    if funcao not in vertices[representacao]:
        opcoes = ", ".join(vertices[representacao].keys())
        raise ValueError(
            f"Funcao {funcao!r} desconhecida para {representacao!r}. "
            f"Opcoes: {opcoes}."
        )

    if funcao == "zero":
        raise ValueError(
            "O Potencial Nulo requer tratamento separado."
        )

    rota = _separar_rota(variavel)

    # Primeira derivada.
    if len(rota) == 1:
        return _resultado_primeira_derivada(
            representacao,
            funcao,
            rota[0],
        )

    primeira, segunda = rota
    naturais, _ = montar_regras(
        representacao,
        funcao,
    )

    # Forma padrão: as duas entradas são as variáveis naturais que
    # determinam a ordem das duas derivações.
    if (
        primeira in naturais
        and segunda in naturais
        and not primeira.startswith(("+", "-"))
        and not segunda.startswith(("+", "-"))
    ):
        preparacao = preparar_derivacao_sucessiva(
            representacao,
            funcao,
            primeira,
            segunda,
        )

    # Forma explícita: a primeira entrada da rota já é a variável
    # intermediária, podendo carregar sinal, por exemplo "-P,S".
    else:
        preparacao = _preparar_intermediaria_explicita(
            representacao,
            funcao,
            primeira,
            segunda,
        )

    return _resultado_derivada_sucessiva(
        preparacao
    )


def main():
    """
    Interface de terminal equivalente à função pública.

    Uso:
        python edigraph_sdigraph.py energia U V
        python edigraph_sdigraph.py energia U "V,S"
        python edigraph_sdigraph.py energia U "-P,S"
    """
    import pprint
    import sys

    if len(sys.argv) == 6 and sys.argv[1] == '--comparar':
        pprint.pprint(comparar_variaveis_duas_ordens(*sys.argv[2:]), sort_dicts=False)
        return
    if len(sys.argv) == 2 and sys.argv[1] == '--verificar':
        resultados = [verificar_ordens(r) for r in vertices]
        pprint.pprint(resultados, sort_dicts=False)
        raise SystemExit(0 if all(r['verificacao_global'] for r in resultados) else 1)

    if len(sys.argv) != 4:
        print(
            "Uso:\n"
            "  python edigraph_sdigraph.py --verificar\n"
            "  python edigraph_sdigraph.py --comparar entropia S U V\n"
            "  python edigraph_sdigraph.py "
            '<representacao> <funcao> "<variavel ou rota>"\n\n'
            "Exemplos:\n"
            "  python edigraph_sdigraph.py energia U V\n"
            '  python edigraph_sdigraph.py energia U "V,S"\n'
            '  python edigraph_sdigraph.py energia U "-P,S"'
        )
        raise SystemExit(2)

    resultado = calcular_derivada(
        sys.argv[1],
        sys.argv[2],
        sys.argv[3],
    )

    pprint.pprint(
        resultado,
        sort_dicts=False,
    )


if __name__ == "__main__":
    main()
