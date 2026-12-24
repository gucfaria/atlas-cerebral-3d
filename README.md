# Brain What? · Atlas cerebral 3D

Atlas 3D interativo do cérebro para o ensino de neuroanatomia e psiquiatria, em português.

**Abrir o atlas:** https://gucfaria.github.io/atlas-cerebral-3d/

> Material didático. Os modelos são médias de grupo, não cérebros de pacientes, e não devem ser usados para
> diagnóstico ou planejamento clínico.

## O que tem

- **Córtex** com as regiões didáticas (agrupadas a partir do atlas de Destrieux), com áreas de Brodmann,
  funções, conexões e relevância clínica.
- **Estruturas profundas:** núcleos da base, tálamo, hipocampo, amígdala, sistema ventricular, corpo caloso,
  hipófise, corpos mamilares, tronco encefálico e cerebelo.
- **Redes funcionais:** modo padrão, executiva central, saliência, recompensa, Papez e alça
  córtico-estriado-tálamo-cortical.
- **Vias animadas:** recompensa (mesolímbica e mesocortical), nigroestriatal, locus coeruleus, rafe, Papez e
  CSTC, mais a circulação do líquor, num hemisfério ou nos dois. São esquemas da direção das projeções, não tractografia.
- **Onde age o remédio:** cena ampliada da sinapse serotoninérgica, com o efeito de um ISRS nos primeiros dias e
  após semanas (simulação ilustrativa). Transportador, autorreceptor e receptores 5-HT1A, 5-HT2A e 5-HT3 têm forma
  própria e legenda; o neurônio seguinte mostra o balanço entre inibição e excitação.
- **Mostrar, ocultar ou isolar** cada estrutura, inclusive o sistema ventricular (oculto por padrão).
- **Cortes** sagital, coronal e axial, com substância cinzenta e branca e a árvore da vida no cerebelo.
- **Modo aula** com roteiros (um para pacientes, dois para residentes), passador de slides e controle de
  videogame, e **quiz** ("Onde fica?" e questões clínicas). Serve qualquer controle que o navegador entregue no
  mapeamento padrão: DualSense, DualShock 4, Xbox e Nintendo Switch Pro.
- **Instalável como aplicativo** (PWA) no celular e no computador; depois da primeira visita, abre sem internet.

## Links diretos

O endereço acompanha o que está na tela e pode ser enviado:

| Endereço | Abre |
|---|---|
| `#r=hipocampo` | uma região |
| `#n=dmn` | uma rede funcional |
| `#c=rew-2` | uma via animada, na etapa 2 |
| `#s=isrs-4` | a sinapse, na etapa 4 |
| `#aula=dopa-3` | um roteiro do modo aula, no passo 3 |
| `#quiz` | o quiz |
| `#abertura` | a animação de abertura, em que o logo vira parte do cérebro |

## Rodar no computador

O navegador bloqueia o carregamento dos dados quando o `index.html` é aberto direto do disco. Use um servidor
local:

```bash
python3 -m http.server 8000
```

e abra http://localhost:8000. No macOS, dois cliques em `abrir-atlas.command` fazem isso sozinhos.

## Arquivos

| Arquivo | Conteúdo |
|---|---|
| `index.html` | A página: HTML, CSS e código JavaScript. |
| `textos.js` | Textos didáticos: regiões, redes, vias, sinapse, roteiros e questões do quiz. |
| `vendor/` | Three.js r128 e OrbitControls, sem modificação. A página funciona sem internet, com servidor local. |
| `manifest.webmanifest`, `sw.js` | Instalação como aplicativo e uso sem internet. |
| `icones/` | Logo e ícones. O "?" é formado pelo núcleo accumbens, pelo caudado com sua cauda e pela amígdala do próprio modelo, vistos em diagonal. |
| `previa.jpg` | Imagem que aparece ao compartilhar o link. |
| `cortex-5.bin` | Hemisférios em fsaverage5 (10.242 vértices cada): carregado primeiro. |
| `cortex-6.bin` | Hemisférios em fsaverage6 (40.962 vértices cada): baixado em segundo plano. |
| `profundas.bin` | Estruturas profundas, ventrículos, tronco e cerebelo. |
| `exportar_cerebro.py` | Gera os três `.bin` a partir dos atlas (instruções no início do arquivo). |
| `LICENSES/` | Textos e avisos de licença de terceiros. |

Os `.bin` são um binário próprio ("ATL1", descrito em `exportar_cerebro.py`) comprimido com gzip; a página os
descomprime com `DecompressionStream`, ou com um descompressor próprio em navegadores antigos. Para regenerá-los:

```bash
python3 -m venv ~/atlas-env && source ~/atlas-env/bin/activate
pip install nilearn scikit-image
python exportar_cerebro.py
```

Os atlas de origem não estão no repositório; o script baixa o AAL3 e o CerebrA e explica onde obter os
arquivos do Destrieux.

## Licenças

Cada parte tem sua licença. Os dados do FreeSurfer e os derivados do AAL3 (GPL) ficam em arquivos separados,
porque as duas licenças não podem ser combinadas numa mesma obra.

| Parte | Licença |
|---|---|
| Código: `index.html`, `sw.js`, `exportar_cerebro.py`, `abrir-atlas.command` | [GNU GPL v3](LICENSE) |
| Textos didáticos: `textos.js` (descrições de regiões, redes e vias, roteiros do modo aula, questões do quiz) | [CC BY-NC 4.0](LICENSES/CC-BY-NC-4.0.txt), © 2026 Gustavo Faria |
| Logo e `icones/` (desenho feito sobre o caudado e o accumbens do AAL3v2 e a amígdala do CerebrA) | [GNU GPL v3](LICENSE) |
| `cortex-5.bin`, `cortex-6.bin` (fsaverage e Destrieux) | [Licença do FreeSurfer, Parte B](LICENSES/FreeSurfer.txt) |
| `vendor/` (Three.js) | [MIT](LICENSES/three.js-MIT.txt) |
| `profundas.bin` | [GNU GPL v3](LICENSE) (derivado do AAL3v2), com dados CC0 (CerebrA) e o [aviso do MNI ICBM152 2009](LICENSES/MNI-ICBM152-2009.txt) |

O AAL3v2 é distribuído "sob os termos da GNU General Public License", sem indicar a versão; nesse caso a
própria GPL permite escolher qualquer versão, e aqui foi escolhida a 3.

## Fontes dos dados

- **fsaverage e atlas de Destrieux** (FreeSurfer). Fischl B e cols., Hum Brain Mapp 1999;8:272–84.
  Destrieux C, Fischl B, Dale A, Halgren E. NeuroImage 2010;53:1–15.
- **AAL3v2.** Rolls ET, Huang CC, Lin CP, Feng J, Joliot M. NeuroImage 2020;206:116189.
  https://www.gin.cnrs.fr/en/tools/aal/
- **CerebrA** (tronco, ventrículos, hipocampo, amígdala). Manera AL, Dadar M, Fonov V, Collins DL. Sci Data
  2020;7:237. CC0. https://gin.g-node.org/doi/CerebrA
- **MNI ICBM152 2009** (corpo caloso, substância branca do cerebelo). Fonov VS e cols. NeuroImage
  2011;54(1):313–27.
- **Three.js** r128 (MIT).

**Estruturas esquemáticas**, que não existem nos atlas usados: cauda do núcleo caudado (traçada pela parede do
ventrículo lateral), árvore da vida do verme (a partir dos lóbulos do AAL3), hipófise (centro em MNI 0, 2,
−32 mm) e corpos mamilares (±3,5, −10, −13,5 mm).

Os atlas vêm de espaços de referência próximos mas não idênticos (fsaverage ≈ MNI305; AAL3 e CerebrA em
variantes do MNI152), o que deixa diferenças de poucos milímetros entre córtex e estruturas profundas.

## Correções e sugestões

Abra uma [issue](https://github.com/gucfaria/atlas-cerebral-3d/issues).
