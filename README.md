# Tutorial: Simulação de Dinâmica Molecular de uma Proteína de Membrana com GROMACS

\<p align="center">   \<img src="images/Cabecalho.png" alt="Cabeçalho" width="100%"> \</p>

**Autor:** Abraham Enrique Guzmán Contreras

> **Guia Passo a Passo de Preparação, Minimização, Equilibração, Produção e Análise de Dinâmica Molecular (MD) de uma proteína transmembrana utilizando GROMACS 2026 e o campo de força CHARMM36m.**

---

## Visão Geral do Tutorial

Este tutorial apresenta um fluxo de trabalho para executar simulações de dinâmica molecular de proteínas de membrana utilizando o **GROMACS 2026**, com etapas de preparação, minimização de energia, equilibração, produção e análise das trajetórias.

O protocolo foi traduzido e adaptado a partir do tutorial original de Jalalypour, Majdolhosseini e Villa (2024).

- **Sistema Modelo:** Canal da maltoporina (porina trimérica — PDB ID: `1MAL`).
- **Proteína:** Maltoporina, uma proteína de membrana externa de bactérias Gram-negativas envolvida no transporte de maltodextrinas.
- **Membrana e Solvente:** Bicamada lipídica de `POPC`, água `TIP3P` e íons neutralizantes.
- **Software:** GROMACS 2026.
- **Campo de Força:** `CHARMM36m`.
- **Preparação do Sistema:** CHARMM-GUI Membrane Builder.
- **Ferramentas Python:** `numpy`, `pandas`, `matplotlib`, `mdtraj` e `nglview`.
- **Ferramentas Opcionais:** VMD (visualização molecular externa) e Xmgrace (plotagem de arquivos `.xvg`).

---

## 1. Preparação da Estrutura e do Sistema

Diferentemente das simulações convencionais de proteínas em solução aquosa, proteínas transmembrana precisam ser inseridas em uma bicamada lipídica, respeitando sua orientação e o ambiente químico da membrana.

Neste tutorial, a preparação do sistema é realizada previamente utilizando o **CHARMM-GUI Membrane Builder**.

### Sistema Modelo: Maltoporina (1MAL)

A estrutura cristalográfica inicial pode ser obtida no banco de dados RCSB PDB:

[https://www.rcsb.org/structure/1MAL](https://www.rcsb.org/structure/1MAL)

O sistema preparado contém:

| Componente     | Descrição                                     |
| -------------- | --------------------------------------------- |
| Proteína       | Canal trimérico da maltoporina                |
| Membrana       | Bicamada lipídica de POPC                     |
| Solvente       | Água TIP3P                                    |
| Íons           | Íons utilizados para neutralização do sistema |
| Campo de força | CHARMM36m                                     |

### Arquivos de Entrada

Após preparar o sistema no CHARMM-GUI, os arquivos necessários para a simulação são organizados no diretório `input/`.

Os principais arquivos são:

| Arquivo           | Função                                               |
| ----------------- | ---------------------------------------------------- |
| `step5_input.gro` | Coordenadas iniciais do sistema solvatado            |
| `step5_input.pdb` | Estrutura de referência em formato PDB               |
| `topol.top`       | Topologia principal do sistema                       |
| `index.ndx`       | Grupos de índice para seleção de componentes         |
| `toppar/`         | Parâmetros CHARMM36m para proteínas, lipídios e íons |
| `*.mdp`           | Arquivos de parâmetros das etapas de simulação       |

> **Nota:** Como o sistema já foi preparado pelo CHARMM-GUI, não é necessário reconstruir a membrana ou adicionar solvente manualmente utilizando `editconf` e `solvate`. O foco deste tutorial está na execução das etapas de dinâmica molecular a partir dos arquivos preparados.

---

## 2. Organização dos Diretórios

O notebook utiliza uma estrutura de diretórios para separar os arquivos de entrada, parâmetros, resultados de referência e arquivos gerados durante a execução.

```text
.
├── <nome_do_notebook>.ipynb
└── data/
    ├── input/
    │   ├── 1mal.pdb
    │   ├── charmm-gui-1MAL/
    │   │   └── gromacs/
    │   │       ├── step5_input.gro
    │   │       ├── step5_input.pdb
    │   │       ├── topol.top
    │   │       ├── index.ndx
    │   │       └── toppar/
    │   └── mdp/
    │       ├── step6.0_minimization.mdp
    │       ├── step6.1_equilibration_NVT_step1.mdp
    │       ├── step6.2_equilibration_NVT_step2.mdp
    │       ├── step6.3_equilibration_NPT_step1.mdp
    │       ├── step6.4_equilibration_NPT_step2.mdp
    │       ├── step6.5_equilibration_NPT_step3.mdp
    │       ├── step6.6_equilibration_NPT_step4.mdp
    │       └── step7_production_revised.mdp
    ├── reference/
    │   └── # Resultados previamente calculados
    └── run/
        └── # Arquivos gerados durante a simulação
```

O diretório `run/` é criado automaticamente pelo notebook e utilizado para armazenar os arquivos intermediários e finais.

---

## 3. Minimização de Energia (EM)

A minimização de energia é a primeira etapa computacional da simulação. Seu objetivo é remover sobreposições atômicas e contatos desfavoráveis, reduzindo as forças excessivas presentes na estrutura inicial.

Neste protocolo, a minimização é realizada utilizando o arquivo `step6.0_minimization.mdp`.

```bash
gmx grompp \
-f step6.0_minimization.mdp \
-c step5_input.gro \
-p topol.top \
-o step6.0_minimization.tpr

gmx mdrun -v -deffnm step6.0_minimization
```

### Verificação da Minimização

A convergência pode ser avaliada pela energia potencial e pela força máxima do sistema.

```bash
printf "Potential\n0\n" | gmx energy \
-f step6.0_minimization.edr \
-o potential.xvg \
-xvg none
```

- **Energia Potencial:** Deve apresentar redução ao longo da minimização.
- **Força Máxima:** Deve atingir o critério definido no arquivo `.mdp`.
- **Estrutura:** Não devem permanecer contatos estéricos excessivos.

---

## 4. Equilibração do Sistema (NVT e NPT)

A equilibração permite que a proteína, os lipídios, o solvente e os íons se ajustem gradualmente às condições termodinâmicas desejadas.

Como a bicamada lipídica é um sistema relativamente sensível a alterações estruturais, o protocolo utiliza várias etapas de equilibração com redução progressiva das restrições de posição (*position restraints*).

São utilizadas restrições específicas para:

- Backbone da proteína (`POSRES_FC_BB`);
- Cadeias laterais da proteína (`POSRES_FC_SC`);
- Cabeças polares dos lipídios (`POSRES_FC_LIPID`);
- Diedros cis dos lipídios (`DIHRES_FC`).

### Fase 1: Equilibração NVT

As duas primeiras etapas utilizam o ensemble NVT, mantendo o volume constante enquanto a temperatura é estabilizada em aproximadamente `303 K`.

**Etapa 6.1 — NVT (Fase 1)**

```bash
gmx grompp \
-f step6.1_equilibration_NVT_step1.mdp \
-c step5_input.gro \
-r step5_input.gro \
-p topol.top \
-o step6.1_equilibration_NVT_step1.tpr

gmx mdrun -v -deffnm step6.1_equilibration_NVT_step1
```

**Etapa 6.2 — NVT (Fase 2)**

```bash
gmx grompp \
-f step6.2_equilibration_NVT_step2.mdp \
-c step6.1_equilibration_NVT_step1.gro \
-r step6.1_equilibration_NVT_step1.gro \
-t step6.1_equilibration_NVT_step1.cpt \
-p topol.top \
-o step6.2_equilibration_NVT_step2.tpr

gmx mdrun -v -deffnm step6.2_equilibration_NVT_step2
```

A segunda fase continua a partir do estado anterior, permitindo o relaxamento gradual das restrições.

### Fase 2: Equilibração NPT

As quatro etapas seguintes utilizam o ensemble NPT, permitindo o ajuste da pressão e da densidade do sistema.

O protocolo utiliza o barostato `C-rescale`, com acoplamento semi-isotrópico, adequado para sistemas contendo membranas.

**Etapa 6.3 — NPT (Fase 1)**

```bash
gmx grompp \
-f step6.3_equilibration_NPT_step1.mdp \
-c step6.2_equilibration_NVT_step2.gro \
-r step6.2_equilibration_NVT_step2.gro \
-t step6.2_equilibration_NVT_step2.cpt \
-p topol.top \
-o step6.3_equilibration_NPT_step1.tpr

gmx mdrun -v -deffnm step6.3_equilibration_NPT_step1
```

**Etapa 6.4 — NPT (Fase 2)**

```bash
gmx grompp \
-f step6.4_equilibration_NPT_step2.mdp \
-c step6.3_equilibration_NPT_step1.gro \
-r step6.3_equilibration_NPT_step1.gro \
-t step6.3_equilibration_NPT_step1.cpt \
-p topol.top \
-o step6.4_equilibration_NPT_step2.tpr

gmx mdrun -v -deffnm step6.4_equilibration_NPT_step2
```

**Etapa 6.5 — NPT (Fase 3)**

```bash
gmx grompp \
-f step6.5_equilibration_NPT_step3.mdp \
-c step6.4_equilibration_NPT_step2.gro \
-r step6.4_equilibration_NPT_step2.gro \
-t step6.4_equilibration_NPT_step2.cpt \
-p topol.top \
-o step6.5_equilibration_NPT_step3.tpr

gmx mdrun -v -deffnm step6.5_equilibration_NPT_step3
```

**Etapa 6.6 — NPT (Fase 4)**

```bash
gmx grompp \
-f step6.6_equilibration_NPT_step4.mdp \
-c step6.5_equilibration_NPT_step3.gro \
-r step6.5_equilibration_NPT_step3.gro \
-t step6.5_equilibration_NPT_step3.cpt \
-p topol.top \
-o step6.6_equilibration_NPT_step4.tpr

gmx mdrun -v -deffnm step6.6_equilibration_NPT_step4
```

### Resumo das Etapas de Equilibração

| Etapa | Ensemble | Principal objetivo                       |
| ----- | -------- | ---------------------------------------- |
| 6.1   | NVT      | Estabilização inicial da temperatura     |
| 6.2   | NVT      | Relaxamento intermediário das restrições |
| 6.3   | NPT      | Ajuste inicial da pressão e do volume    |
| 6.4   | NPT      | Redução das restrições                   |
| 6.5   | NPT      | Relaxamento estrutural da membrana       |
| 6.6   | NPT      | Preparação para a produção               |

> **Atenção:** Os comandos acima representam a sequência geral de execução. As opções de acoplamento, grupos de temperatura, pressão, restrições e condições de contorno devem permanecer consistentes com os arquivos `.mdp` fornecidos pelo CHARMM-GUI.

---

## 5. Dinâmica Molecular de Produção (100 ns)

Após a equilibração, inicia-se a etapa de produção, na qual o sistema evolui sem as restrições posicionais utilizadas nas etapas anteriores.

O protocolo utiliza o arquivo `step7_production_revised.mdp`, com duração de `100 ns`, correspondente a 50.000.000 de passos de integração, considerando um passo de tempo de `2 fs`.

```bash
gmx grompp \
-f step7_production_revised.mdp \
-c step6.6_equilibration_NPT_step4.gro \
-t step6.6_equilibration_NPT_step4.cpt \
-p topol.top \
-o step7_production.tpr

gmx mdrun -v -deffnm step7_production
```

### Considerações Computacionais

A produção completa pode gerar aproximadamente `9 GB` de dados, dependendo da frequência de escrita e das configurações de saída da trajetória.

Para facilitar as análises didáticas, o tutorial também disponibiliza uma trajetória reduzida:

```text
step7_production_traj_comp_skip500.xtc
```

Esse arquivo contém um quadro a cada 500 quadros da trajetória original, reduzindo significativamente o tamanho dos dados utilizados nas análises.

---

## 6. Pós-processamento e Análise da Trajetória

Após a produção, são realizadas análises para avaliar a estabilidade estrutural e as propriedades físicas do sistema.

### Energia, Temperatura e Pressão (`gmx energy`)

A ferramenta `gmx energy` permite extrair propriedades termodinâmicas dos arquivos de energia `.edr`.

```bash
# Energia potencial
echo "Potential" | gmx energy \
-f step7_production.edr \
-o potential.xvg \
-xvg none

# Temperatura
echo "Temperature" | gmx energy \
-f step7_production.edr \
-o temperature.xvg \
-xvg none

# Pressão
echo "Pressure" | gmx energy \
-f step7_production.edr \
-o pressure.xvg \
-xvg none

# Energia total
echo "Total Energy" | gmx energy \
-f step7_production.edr \
-o total_energy.xvg \
-xvg none
```

Essas propriedades permitem verificar se o sistema permanece próximo das condições termodinâmicas estabelecidas durante a equilibração.

### Estabilidade Estrutural (`gmx rms`)

O RMSD (*Root Mean Square Deviation*) mede o desvio estrutural de uma seleção de átomos em relação a uma estrutura de referência.

No caso da maltoporina, essa análise permite acompanhar alterações conformacionais do backbone proteico durante a simulação.

```bash
gmx rms \
-s step7_production.tpr \
-f step7_production.xtc \
-o rmsd.xvg \
-tu ns \
-xvg none
```

### Visualização Molecular (`MDTraj` e `nglview`)

O notebook utiliza `MDTraj` para carregar e manipular trajetórias e `nglview` para visualizar o sistema em três dimensões diretamente no Jupyter Notebook.

```python
import mdtraj as md
import nglview as nv

# Carregar estrutura e trajetória
traj = md.load(
    "step7_production_traj_comp_skip500.xtc",
    top="step5_input.pdb"
)

# Visualização interativa
view = nv.show_mdtraj(traj)
view
```

A visualização permite inspecionar:

- Estrutura tridimensional da maltoporina;
- Organização da bicamada de POPC;
- Distribuição das moléculas de água TIP3P;
- Presença e distribuição dos íons;
- Alterações conformacionais ao longo da trajetória.

---

## 7. Execução de Múltiplas Réplicas

Para aumentar a robustez estatística das análises, podem ser realizadas simulações independentes utilizando diferentes sementes aleatórias.

O GROMACS permite executar múltiplas réplicas simultaneamente utilizando MPI e a opção `-multidir`.

Primeiramente, são criados diretórios independentes:

```bash
mkdir Rep1 Rep2 Rep3 Rep4
```

Cada diretório deve conter seu próprio arquivo de entrada `.tpr`, preparado com uma semente aleatória diferente quando aplicável.

A execução pode ser realizada com:

```bash
mpirun -np 4 gmx_mpi mdrun \
-v \
-s step7_production.tpr \
-multidir Rep1 Rep2 Rep3 Rep4 \
-cpi
```

> **Nota:** Cada réplica deve possuir arquivos de entrada e checkpoints independentes. A utilização de `-multidir` exige que os diretórios estejam preparados corretamente, incluindo os respectivos arquivos `.tpr`.

---

## 8. Execução do Notebook

O tutorial foi organizado para permitir tanto a execução completa das simulações quanto a utilização de resultados previamente calculados.

### Modo 1: Execução Completa

As células ímpares (`##1##`, `##3##`, `##9##` etc.) contêm os comandos para executar as etapas diretamente utilizando o GROMACS instalado na máquina.

Por padrão, os comandos `gmx mdrun` aparecem comentados com `#!`.

Para executar uma simulação, basta remover um dos caracteres `#` da linha correspondente.

### Modo 2: Resultados de Referência

As células pares (`##2##`, `##4##`, `##10##` etc.) permitem copiar os resultados previamente calculados do diretório `data/reference/` para `data/run/`.

Esse modo possibilita avançar diretamente para as etapas de verificação, visualização e análise, sem executar novamente todas as simulações.

### Dependências Python

Instale os pacotes necessários no ambiente utilizado pelo Jupyter:

```bash
pip install numpy pandas matplotlib mdtraj nglview jupyterlab
```

Também é necessário possuir uma instalação funcional do GROMACS 2026 e configurar corretamente seu acesso pelo terminal utilizado pelo notebook.

---

## 9. Referências

1. JALALYPOUR, F.; MAJDOLHOSSEINI, M.; VILLA, A. *Beginner's Guide: How to Run a Molecular Dynamics Simulation of a Membrane Protein Using GROMACS*. Zenodo, 2024. Disponível em: [https://doi.org/10.5281/zenodo.10952993](https://doi.org/10.5281/zenodo.10952993).

2. JALALYPOUR, F.; HOWARD, R. J.; LINDAHL, E. *An Allosteric Cholesterol Site in Glycine Receptors Characterized Through Molecular Simulations*. bioRxiv, 2024. DOI: [https://doi.org/10.1101/2024.03.05.583408](https://doi.org/10.1101/2024.03.05.583408).

3. YVONNESDOTTER, L. et al. *Automated Simulation-Based Membrane-Protein Refinement into Cryo-EM Data*. Biophysical Journal, 2023. DOI: [https://doi.org/10.1016/j.bpj.2023.05.033](https://doi.org/10.1016/j.bpj.2023.05.033).

4. HUANG, J. et al. *CHARMM36m: An Improved Force Field for Folded and Intrinsically Disordered Proteins*. Nature Methods, 2017. DOI: [https://doi.org/10.1038/nmeth.4067](https://doi.org/10.1038/nmeth.4067).

5. RCSB PROTEIN DATA BANK. *Maltoporin (PDB ID: 1MAL)*. Disponível em: [https://www.rcsb.org/structure/1MAL](https://www.rcsb.org/structure/1MAL).
