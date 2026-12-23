# Trabalho de Redes UFRJ

Bufferbloat, controle de congestionamento e a geometria da informação do AIMD.

**Autores:** Ana Luisa dos Santos Barbosa, Isac Freire, Luiz Ricardo,
Marcus Vinícius, Pedro Arcanjo
**Repositório:** https://github.com/isacnewrit/trabalho-redes-ig-ufrj
**Apresentação do Trabalho** https://www.youtube.com/watch?v=z4tpK_sM8gI

A criação do ambiente, as configurações e a estrutura do trabalho foram baseadas no repositório `trabalho-redes-ig`, disponibilizado na disciplina de Redes de Computadores (UFRJ).

Código, dados e análises das Partes 2 a 6. 

## Instalação

```bash
sudo apt install mininet openvswitch-switch openvswitch-testcontroller iperf iperf3 \
     ethtool git python3-numpy python3-pandas python3-matplotlib
sudo modprobe -a sch_netem sch_red  # se falhar: sudo apt install linux-modules-extra-$(uname -r)
sudo modprobe tcp_scalable          # para a Parte 5
```


## Estrutura

O relatório completo está na pasta `enunciado/`. Os resultados gerados e os scripts de
análise de cada parte ficam em pastas separadas dentro de `dados/`.

```
ig_starter/
├── dumbbell.py, plot_cwnd.py, ig_metrics.py, ...   # arquivos base (tabela abaixo)                                    # relatório completo
├── figuras   # imagens do relatório
└── dados/
    ├── p2/   parte2.py     # análise da Parte 2
    ├── p3/   parte3.py     # AIMD ideal e injustiça
    ├── p4/   rep1, rep2..  # dados das 5 rodadas 
    ├── p5/   parte5.py     # lei de escala janela × perda (5.1 e 5.2)
    └── p6/   parte6.py     # bônus B21 (check)
enunciado/   
    ├── figuras             #imagens do relatório pdf e tex
    ├── relatório.pdf   
    ├── relatório.tex
    ├── main.tex  
    └── enunciado.pdf  
```

### Arquivos adicionados pelo grupo

| arquivo | o que faz |
|---|---|
| `dados/p2/parte2.py` | RTT, fila, pico/vale do dente de serra e vazão das rodadas `q20` e `q100` (itens 2.2 a 2.4) |
| `dados/p3/parte3.py` | AIMD ideal a partir de (8, 2), com `U` e `I` por passo e a comparação de `U` com `u²` (itens 3.1 e 3.2) |
| `dados/p4/` | Dados das medições para cálculo e amostragem da decomposição pitagórica |
| `dados/p5/parte5.py` | lei da escala, perda e medições |
| `dados/p6/parte6.py` | bônus - Modelagem de rede e cálculo de fluxo baseado em justiça |


### Arquivos base (UFRJ)

| arquivo | o que faz |
|---|---|
| `dumbbell.py` | topologia haltere com `n` emissores; RTT por fluxo; gargalo com taxa `C`, buffer `B`, RED ou perda aleatória; inicia os fluxos escalonados e os monitores; grava CSVs e `metadata.json` |
| `cwnd_monitor.py` | amostra `ss -tin` dentro do host emissor (chamado pelo `dumbbell.py`) |
| `ig_metrics.py` | injustiça `U`, ineficiência `I`, `D_IS`, leitura e alinhamento dos CSVs. **Dois TODOs fazem parte do trabalho**: `detect_backoffs` (Parte 4) e `sync_estimate` (bônus de sincronização) |
| `plot_cwnd.py` | gráfico da cwnd por fluxo, mais a fila (`--qmon`) e o RTT do ping (`--ping`) quando houver |
| `run_p4.sh` | varredura de exemplo da Parte 4, com repetições e retomada |
| `simula_aimd.py` | verificação numérica da teoria (Seção 3 do enunciado): identidade pitagórica, contração por β², expoentes binomiais, interpolação por sincronização parcial; `--skip-interpolation` pula a parte mais lenta |
| `simula_cubic.py` | expoente 4/3 do CUBIC sob perda periódica |

## Como rodar

Todos os comandos partem de `ig_starter/`. O `dumbbell.py` precisa de `sudo`; os scripts de
análise (`parteN.py`) não.

```bash
# Parte 2: um fluxo Reno, gargalo de 1,5 Mb/s; compara buffers de 20 e 100 pacotes,
# com gráfico de janela, fila e RTT
sudo python3 dumbbell.py --n 1 --cc reno --rtt-ms 20 --bw 1.5 --buffer 20 \
     --duration 200 --qmon --ping --out dados/p2/q20
python3 plot_cwnd.py dados/p2/q20 -o dados/p2/q20/p2-q20.png

sudo python3 dumbbell.py --n 1 --cc reno --rtt-ms 20 --bw 1.5 --buffer 100 \
     --duration 200 --qmon --ping --out dados/p2/q100
python3 plot_cwnd.py dados/p2/q100 -o dados/p2/q100/p2-q100.png

python3 dados/p2/parte2.py


# Parte 3: o desenho do AIMD
sudo python3 dumbbell.py --n 2 --cc reno --rtt-ms 40 --bw 10 --buffer 100 \
     --duration 200 --out dados/p3/reno-n2-q100

python3 dados/p3/parte3.py    # salva dados/p3/reno-n2-q100/aimd_ideal.png


# Parte 4: dois fluxos Reno, RTT 40 ms, 10 Mb/s, buffer de 100 pacotes, inícios a cada 15 s
sudo python3 dumbbell.py --n 2 --cc reno --rtt-ms 40 --bw 10 --buffer 100 \
     --stagger 15 --duration 120 --qmon --out dados/p4/reno-n2-B100/rep1
python3 plot_cwnd.py dados/p4/reno-n2-B100/rep1 -o p4-cwnd-reno-n2-B100.png
# análise: (a preencher)


# Parte 5: um fluxo Reno, RTT 100 ms, 50 Mb/s, buffer 2000, perda p = 2e-4, 1e-3, 5e-3, 2e-2
# (--loss é em PORCENTO), 3 repetições de 200 s cada (~45 min) e a análise
sudo ./run_p5.sh
# análise (sem sudo): janela média, ajuste log-log, alpha com IC 95%, gráfico p5-scaling.png
python3 dados/p5/parte5.py
# sem VM: aba Actions > "Parte 5 (...)" > Run workflow; baixar o artefato dados-p5 e
# descompactar em ig_starter/dados/p5/


# Parte 6, bônus de sincronização: três fluxos Reno com RTTs 20/40/60 ms, RED no gargalo
sudo python3 dumbbell.py --n 3 --cc reno --rtt-ms 20,40,60 --bw 10 --buffer 100 \
     --red --duration 200 --out dados/p6/red-B100/rep1

python3 dados/p6/parte6.py


# todas as opções do dumbbell.py
sudo python3 dumbbell.py -h
```
