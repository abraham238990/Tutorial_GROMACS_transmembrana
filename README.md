<<<<<<< HEAD
# Guia para Iniciantes: Simulação de Dinâmica Molecular de Proteína de Membrana com GROMACS

Tutorial prático em Jupyter Notebook para executar, equilibrar e analisar a simulação de dinâmica molecular (DM) de uma proteína transmembrana utilizando o **GROMACS 2026** e o campo de força **CHARMM36m**. Este material foi traduzido e adaptado por **Abraham Enrique Guzmán Contreras** a partir do tutorial original de Farzaneh Jalalypour, Maryam Majdolhosseini e Alessandra Villa ([DOI: 10.5281/zenodo.10952993](https://doi.org/10.5281/zenodo.10952993)).

---

## Visão Geral e Sistema Modelo

O fluxo de trabalho utiliza como sistema modelo o **canal da maltoporina** (código PDB: [`1MAL`](https://www.rcsb.org/structure/1MAL)), uma porina trimérica localizada na membrana externa de bactérias Gram-negativas responsável pela translocação de maltodextrinas.

* **Proteína:** Canal trimérico da maltoporina (`1MAL`)
* **Membrana e Solvente:** Bicamada lipídica de **POPC**, solvatada com moléculas de água **TIP3P** e íons neutralizantes
* **Pré-processamento:** Sistema montado e orientado previamente via **CHARMM-GUI Membrane Builder**
* **Campo de Força:** CHARMM36m (`toppar/` gerado pelo CHARMM-GUI)
* **Tempo estimado de leitura/execução guiada:** ~40 minutos (utilizando os arquivos de referência pré-calculados)



---

## Pré-requisitos e Dependências

Para executar o notebook localmente, certifique-se de ter instalados:

* **Motor de Simulação:** GROMACS `2026` (com suporte a MPI caso deseje rodar múltiplas réplicas via `gmx_mpi`)
* **Ambiente Python (Jupyter Notebook / JupyterLab):**
* `numpy`
* `pandas`
* `matplotlib`
* `mdtraj`
* `nglview` (visualização molecular interativa 3D dentro das células)


* **Ferramentas Opcionais:** VMD (visualização estrutural externa) e Xmgrace (plotagem alternativa de arquivos `.xvg`)



---

## Estrutura de Diretórios

O notebook organiza os arquivos de entrada, execução e referência dentro da pasta `data/`:

```text
.
├── <nome_do_notebook>.ipynb
└── data/
    ├── input/
    │   ├── 1mal.pdb                          # Estrutura cristalográfica inicial (RCSB PDB)
    │   ├── charmm-gui-1MAL/
    │   │   └── gromacs/
    │   │       ├── step5_input.gro           # Coordenadas iniciais do sistema solvatado
    │   │       ├── step5_input.pdb           # Estrutura de referência em formato PDB
    │   │       ├── topol.top                 # Topologia principal do sistema
    │   │       ├── index.ndx                 # Grupos de índice (SOLU, MEMB, SOLV, SOLU_MEMB, SYSTEM)
    │   │       └── toppar/                   # Parâmetros CHARMM36m (.itp) de proteína, lipídios e íons
    │   └── mdp/                              # Arquivos de parâmetros personalizados para cada etapa
    │       ├── step6.0_minimization.mdp
    │       ├── step6.1_equilibration_NVT_step1.mdp
    │       ├── step6.2_equilibration_NVT_step2.mdp
    │       ├── step6.3_equilibration_NPT_step1.mdp
    │       ├── step6.4_equilibration_NPT_step2.mdp
    │       ├── step6.5_equilibration_NPT_step3.mdp
    │       ├── step6.6_equilibration_NPT_step4.mdp
    │       └── step7_production_revised.mdp
    ├── reference/                            # Arquivos de saída pré-calculados (minimização, NVT, NPT e produção)
    └── run/                                  # Diretório de trabalho criado automaticamente pelo notebook
```[cite: 1]

---

## Etapas da Simulação

O protocolo emprega a liberação gradual de restrições de posição (*position restraints* no *backbone* `POSRES_FC_BB`, cadeias laterais `POSRES_FC_SC`, cabeças polares de POPC `POSRES_FC_LIPID` e diedros *cis* `DIHRES_FC`) para evitar colapsos estruturais ou deformações na bicamada lipídica[cite: 1]:

| Etapa | Arquivo `.mdp` | Ensemble / Regime | Principais Configurações |
| :--- | :--- | :--- | :--- |
| **6.0** | `step6.0_minimization.mdp` | Minimização de Energia (EM) | Remoção de choques estéricos (`emtol = 1000.0 kJ/(mol·nm)`) |
| **6.1** | `step6.1_equilibration_NVT_step1.mdp` | Equilibração NVT (Fase 1) | Termostato *v-rescale* (~303 K) acoplado a `SOLU_MEMB` e `SOLV`; restrições fortes |
| **6.2** | `step6.2_equilibration_NVT_step2.mdp` | Equilibração NVT (Fase 2) | Relaxamento intermediário das constantes de força de restrição |
| **6.3** | `step6.3_equilibration_NPT_step1.mdp` | Equilibração NPT (Fase 1) | Barostato *c-rescale* semi-isotrópico (`1.0 bar`, `tau_p = 5.0 ps`) |
| **6.4** | `step6.4_equilibration_NPT_step2.mdp` | Equilibração NPT (Fase 2) | Redução progressiva das restrições na proteína e nos lipídios |
| **6.5** | `step6.5_equilibration_NPT_step3.mdp` | Equilibração NPT (Fase 3) | Continuação do relaxamento estrutural e ajuste de densidade da membrana |
| **6.6** | `step6.6_equilibration_NPT_step4.mdp` | Equilibração NPT (Fase 4) | Restrições mínimas antes da liberação total do sistema |
| **7.0** | `step7_production_revised.mdp` | Produção NPT | Simulação sem restrições de 100 ns (50.000.000 de passos) |[cite: 1]

---

## Como Utilizar o Notebook

1. **Inicie o Jupyter** no diretório raiz do repositório e abra o notebook. A primeira célula alterará o diretório ativo para `data/` e criará a subpasta `data/run/` para receber os arquivos de topologia, estrutura e `.mdp`[cite: 1].
2. **Escolha o modo de execução (Células Ímpares vs. Pares):**
   * **Execução completa (Células Ímpares — `##1##`, `##3##`, `##9##`, etc.):** Os comandos `gmx mdrun` vêm comentados com `#!` por padrão. Remova um `#` das linhas desejadas para rodar as simulações diretamente na sua máquina.
   * **Modo rápido com resultados prontos (Células Pares — `##2##`, `##4##`, `##10##`, etc.):** Execute as células pares para copiar os arquivos já simulados de `data/reference/` para `data/run/`, permitindo avançar imediatamente para as etapas de verificação e análise[cite: 1].
3. **Atenção à Etapa de Produção (Célula `##19.2##`):** A corrida completa de 100 ns gera aproximadamente **9 GB (9028 MB)** de dados e exige recursos computacionais dedicados (como clusters HPC/GPU). Para fins didáticos no notebook, a célula `##20##` importa uma trajetória reduzida (`step7_production_traj_comp_skip500.xtc`) contendo 1 a cada 500 quadros[cite: 1].
4. **Execução de Múltiplas Réplicas (Opcional):** O notebook inclui instruções para gerar arquivos `.tpr` independentes (variando a semente aleatória `gen-seed`/`ld-seed`) e executá-los simultaneamente via MPI:
   ```bash
   mkdir Rep1 Rep2 Rep3 Rep4
   mpirun -np 4 gmx_mpi mdrun -v -s step7_production.tpr -multidir Rep1 Rep2 Rep3 Rep4 -cpi
   ```[cite: 1]

---

## Análises e Visualização Incluídas

Ao longo e ao final do protocolo, o notebook realiza diagnósticos quantitativos e visuais utilizando ferramentas nativas do GROMACS com a flag `-xvg none` (facilitando a leitura direta via `pandas`):

* **Convergência Termodinâmica (`gmx energy`):** Extração e plotagem da energia potencial (EM), estabilização da temperatura em ~303 K (NVT/Produção), flutuação da pressão em torno de 1 bar (NPT/Produção) e energia total[cite: 1].
* **Estabilidade Estrutural (`gmx rms`):** Cálculo do desvio quadrático médio (RMSD) do *backbone* da maltoporina ao longo da trajetória de produção (esperado entre 1 e 2 Å)[cite: 1].
* **Visualização Interativa 3D (`nglview` e `MDTraj`):** Inspeção da proteína, bicamada de POPC, água TIP3P, íons e animação da dinâmica conformacional diretamente no navegador[cite: 1].

---

## Referências

1. Jalalypour, F., Majdolhosseini, M., & Villa, A. *Beginner's Guide: How to Run a Molecular Dynamics Simulation of a Membrane Protein Using GROMACS*. Zenodo. [https://doi.org/10.5281/zenodo.10952993](https://doi.org/10.5281/zenodo.10952993)
2. Jalalypour, F., Howard, R. J., & Lindahl, E. (2024). *An Allosteric Cholesterol Site in Glycine Receptors Characterized Through Molecular Simulations*. bioRxiv. [https://doi.org/10.1101/2024.03.05.583408](https://doi.org/10.1101/2024.03.05.583408)
3. Yvonnesdotter, L., Rovšnik, U., Blau, C., Lycksell, M., Howard, R. J., & Lindahl, E. (2023). *Automated Simulation-Based Membrane-Protein Refinement into Cryo-EM Data*. Biophysical Journal. [https://doi.org/10.1016/j.bpj.2023.05.033](https://doi.org/10.1016/j.bpj.2023.05.033)
4. Huang, J., Rauscher, S., Nawrocki, G., Ran, T., Feig, M., De Groot, B. L., Grubmüller, H., & MacKerell Jr., A. D. (2017). *CHARMM36m: An Improved Force Field for Folded and Intrinsically Disordered Proteins*. Nature Methods. [https://doi.org/10.1038/nmeth.4067](https://doi.org/10.1038/nmeth.4067)[cite: 1]
=======
# Tutorial_GROMACS_transmembrana
Este repositório contém um tutorial introdutório sobre simulações de dinâmica molecular utilizando o GROMACS, com foco no estudo de proteínas em solução aquosa.
>>>>>>> 9ee005084df8b5029a7d4267d9c4db83b5bb8233
