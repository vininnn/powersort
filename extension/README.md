# Multiway Powersort com k > 4: protótipos

Código da proposta "Análise Experimental do Desempenho do Multiway Powersort para Diferentes Valores de k" (UTFPR, Campo Mourão).

- `mergetree_sim.cpp`: simula a árvore de merge do k-way Powersort (k potência de 2) e calcula o custo de merge M e a fração f_k do custo vinda de merges não cheios.
- `kway_proto.cpp`: Powersort k-way genérico para inteiros (árvore de vencedores com sentinela), que ordena de fato e mede o tempo. Descarta a 1ª repetição e usa a t de Student no IC95%.
- `results/structural/`: resultados das simulações estruturais.
- `results/performance/`: resultados dos testes de desempenho.

Os protótipos reutilizam os geradores de entrada disponibilizados em `src/inputs.h`, pertencente ao repositório original dos autores.

## Compilar
Execute os comandos a partir da raiz do repositório (`powersort/`):
```text
    g++ -std=c++17 -O2 -Wall -Wextra -I./src extension/mergetree_sim.cpp -o extension/mergetree_sim
    g++ -std=c++17 -O2 -Wall -Wextra -I./src extension/kway_proto.cpp -o extension/kway_proto
```

## Executar
Os programas recebem `n`, o tipo de entrada, o número de repetições e, opcionalmente,
uma seed. Ambos testam `k = 2, 4, 8, 16, 32, 64, 128, 256`.
```text
    ./extension/mergetree_sim <n> <rp|runs-sqrtn> <reps> [seed]
    ./extension/kway_proto <n> <rp|runs-sqrtn> <reps> [seed]
```

Exemplos:
```text
    VERBOSE=1 ./extension/mergetree_sim 1000000 runs-sqrtn 10 439569436534
    ./extension/kway_proto 1000000 runs-sqrtn 10 439569436534
```

Resultados estruturais (M, f_k) dependem só da semente e das entradas. 
Tempos dependem da máquina (registre CPU, caches, RAM, SO e versão do g++).
