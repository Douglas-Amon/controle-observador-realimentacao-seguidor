
# 🎛️ Bancada de Controle — Streamlit

Aplicativo desenvolvido para a disciplina **Projeto de Sistemas de Controle**, com seis módulos de resolução de exercícios de sistemas de controle.

O aplicativo apresenta as resoluções **passo a passo**, incluindo cálculos intermediários, matrizes, equações matemáticas e verificações dos resultados.

## 🚀 Acessar o aplicativo

[**[Abrir a Bancada de Controle no Streamlit]([[(https://controle-observador-realimentacao-seguidor-zrjvb3jpcwp8ongeqvo.streamlit.app/))])**](https://controle-observador-realimentacao-seguidor-zrjvb3jpcwp8ongeqvo.streamlit.app/)


## 📚 Módulos disponíveis

| Nº | Módulo | Funcionalidades |
|---|---|---|
| 1 | Análise de sistemas | Faddeev–LeVerrier, polos, estabilidade, controlabilidade e observabilidade |
| 2 | Realimentação de estados | Fórmula de Ackermann, cálculo de ganhos e verificação da malha fechada |
| 3 | Observador de estados | Ackermann dual, ganho do observador e verificação dos polos |
| 4 | Discretização | Matrizes G e H pela transformada de Laplace (com exponencial da matriz aumentada como reserva) |
| 5 | Formas canônicas | Representações canônicas e transformações de similaridade |
| 6 | Seguidor de referência | Projeto contínuo e discreto pelas convenções UFRN e Ogata/Franklin |

---

## 🔬 1. Análise de sistemas

O módulo realiza:

- Cálculo do polinômio característico pelo método de Faddeev–LeVerrier, mostrando cada iteração.
- Determinação dos autovalores (polos).
- Análise de estabilidade no plano contínuo (s) ou discreto (z).
- Construção da matriz de controlabilidade.
- Construção da matriz de observabilidade.
- Cálculo do determinante e do posto das matrizes.

### Matriz de controlabilidade

```text
Wc = [B  AB  A²B  ...  A⁽ⁿ⁻¹⁾B]
```

### Matriz de observabilidade

```text
     [ C       ]
Wo = [ CA      ]
     [ CA²     ]
     [ ...     ]
     [ CA⁽ⁿ⁻¹⁾ ]
```

### Condições de controlabilidade e observabilidade

Um sistema de ordem `n` é completamente controlável quando:

```text
posto(Wc) = n
```

É completamente observável quando:

```text
posto(Wo) = n
```

Para matrizes quadradas, também é possível verificar o determinante:

```text
det(Wc) != 0
det(Wo) != 0
```

---

## 🎯 2. Realimentação de estados

O módulo calcula o ganho de realimentação utilizando a fórmula de Ackermann.

São apresentados:

- Polinômio característico desejado.
- Cálculo detalhado da matriz polinomial.
- Matriz de controlabilidade.
- Inversa da matriz de controlabilidade (somente o resultado).
- Cálculo do ganho de realimentação.
- Verificação dos polos da malha fechada.

### Convenção de controle

```text
u = Kx
```

### Matriz de malha fechada

```text
Amf = A + BK
```

### Fórmula de Ackermann

```text
K = -enᵀ * inv(Wc) * qc(A)
```

Em que:

```text
enᵀ = [0  0  ...  1]
```

- `Wc`: matriz de controlabilidade.
- `inv(Wc)`: inversa da matriz de controlabilidade.
- `qc(A)`: polinômio característico desejado avaliado na matriz A.
- `enᵀ`: vetor linha que seleciona a última linha da matriz resultante.

A verificação é realizada comparando os autovalores de `Amf` com os polos desejados.

---

## 👁️ 3. Observador de estados

O módulo realiza o projeto de observadores pelo princípio da dualidade.

São apresentados:

- Polinômio característico desejado do observador.
- Matriz de observabilidade.
- Inversa da matriz de observabilidade.
- Cálculo do ganho do observador.
- Verificação dos autovalores da dinâmica do erro.

### Dinâmica do erro de estimação

```text
d(x_til)/dt = (A - LC) * x_til
```

Em que `x_til` representa o erro de estimação.

### Matriz do observador

```text
Ao = A - LC
```

### Ganho do observador

Para um sistema SISO observável:

```text
L = qo(A) * inv(Wo) * en
```

Em que:

```text
     [0]
en = [0]
     [.]
     [1]
```

- `qo(A)`: polinômio característico desejado do observador avaliado em A.
- `Wo`: matriz de observabilidade.
- `en`: último vetor da base canônica.

A verificação é realizada pelos autovalores de:

```text
A - LC
```

---

## ⏱️ 4. Discretização

O módulo converte modelos contínuos para discretos (retentor de ordem zero) pelo método da **transformada de Laplace**, o mesmo do formulário da disciplina.

### Modelo contínuo → discreto

```text
dx(t)/dt = Ax(t) + Bu(t)   ⟹   x[k+1] = Gx[k] + Hu[k]
```

### Passo a passo

```text
1. sI - A e det(sI - A)                (polos)
2. (sI - A)⁻¹                          (funções racionais de s)
3. frações parciais de cada elemento
4. e^(At) = L⁻¹{ (sI - A)⁻¹ }          (matriz em função de t)
5. G = e^(AT)                          (avalia em t = T)
6. H = integral de 0 até T de e^(Aτ)·B dτ
```

O cálculo é simbólico (SymPy) e o resultado é conferido contra a exponencial numérica da matriz.

### Quando o Laplace simbólico não é viável

Se os polos não têm forma fechada simples (fator irredutível de grau > 2) ou a ordem é maior que 4, o aplicativo avisa e usa a exponencial da matriz aumentada:

```text
         [ A  B ]       [ G  H ]
exp( T · [      ] )  =  [      ]
         [ 0  0 ]       [ 0  I ]
```

---

## 🔄 5. Formas canônicas

O módulo permite obter representações em espaço de estados a partir de:

- Função de transferência.
- Matrizes de espaço de estados.
- Transformações de similaridade.
- Procedimentos de Ogata.

### Transformação de estados

```text
x = Tz
```

### Matrizes transformadas

```text
A_barra = inv(T) * A * T
```

```text
B_barra = inv(T) * B
```

```text
C_barra = C * T
```

Em que:

- `T`: matriz de transformação não singular.
- `inv(T)`: inversa da matriz de transformação.
- `A_barra`: matriz de estados transformada.
- `B_barra`: matriz de entrada transformada.
- `C_barra`: matriz de saída transformada.

O aplicativo apresenta as expressões simbólicas gerais e os valores numéricos calculados.

---

## 🎛️ 6. Seguidor de referência

O módulo realiza projetos de seguidores de referência para sistemas contínuos e discretos.

São consideradas diferentes convenções de sinal utilizadas na disciplina e em referências clássicas.

### 6.1. Seguidor contínuo — Convenção UFRN

Define-se o erro:

```text
e = y - r
```

### Matriz aumentada

Para a ordem de estados aumentados `(xi, x)`:

```text
     [ 0  C ]
Aa = [      ]
     [ 0  A ]
```

### Vetor de entrada aumentado

```text
     [ 0 ]
Ba = [   ]
     [ B ]
```

### Ganho aumentado

```text
Ka = [0  ...  1] * inv(Wa) * qc(Aa)
```

Em que:

- `Wa`: matriz de controlabilidade do sistema aumentado.
- `qc(Aa)`: polinômio desejado avaliado na matriz aumentada.

### Lei de controle

```text
u = -k1 * integral(e dt) - K2*x
```

### Matriz de malha fechada

```text
Amf = Aa - Ba*Ka
```

---

### 6.2. Seguidor contínuo — Convenção Ogata

### Matriz aumentada

```text
     [ 0  C ]
Aa = [      ]
     [ 0  A ]
```

### Ganho aumentado

```text
Ka = -[0  ...  1] * inv(Wa) * qc(Aa)
```

### Lei de controle

```text
u = k1 * integral(e dt) + K2*x
```

### Matriz de malha fechada

```text
Amf = Aa + Ba*Ka
```

A principal diferença em relação à convenção UFRN está no sinal adotado para o ganho e na lei de controle.

---

### 6.3. Seguidor discreto — Convenção UFRN (apostila §7.18 / formulário da Lista 4)

Notação idêntica à da apostila (eqs. 7.44–7.48) e do formulário do 4º Exercício da 3ª Unidade.

### Integrador do erro e lei de controle (eq. 7.44)

```text
v(k) = v(k-1) + r(k) - y(k)          e(k) = r(k) - y(k)
u(k) = -k2*x(k) + k1*v(k)
```

- `k2`: ganho dos estados (vetor linha 1×n)
- `k1`: ganho do integrador `v` (escalar)

### Sistema auxiliar (formulário)

```text
[ x_e(k+1) ]   [ G  H ] [ x_e(k) ]   [ 0 ]
[ u_e(k+1) ] = [ 0  0 ] [ u_e(k) ] + [ 1 ] w(k)        ξ(k+1) = Ĝ ξ(k) + Ĥ w(k)
```

com `x_e(k) = x(k) - x(∞)`, `u_e(k) = u(k) - u(∞)` e realimentação `w(k) = K̂ ξ(k)` (malha `Ĝ + ĤK̂`).

### Ganho auxiliar (formulário)

```text
K̂ = -[0  0  ...  1] * inv(Wc(Ĝ)) * qc(Ĝ)          Wc(Ĝ) = [Ĥ  ĜĤ  ...  Ĝ^n Ĥ]
```

### Matriz M e ganhos finais

```text
    [ G - I   H  ]
M = [            ]          [k2  k1] = [ -K̂ + [0 ... 0 1] ] * inv(M)
    [  CG    CH  ]
```

> **Sobre o sinal de K̂:** o formulário escreve `[k2 k1] = [K̂ + [0 1]] M⁻¹` para o K̂ da apostila,
> que não tem o sinal negativo. Com o K̂ do formulário (já negativo), o termo entra trocado:
> `-K̂ + [0 1]`. É essa a conta que reproduz os números da resolução: K̂ = [−0,5047 −0,4374 −0,4679]
> leva a [k2 k1] = [2,1576 1,5298 −0,2523]. Somar o K̂ negativo direto daria [−0,1576 0,4703 0,2523],
> com polos errados.

### Verificação

O app monta a matriz dinâmica da eq. (7.46), nas variáveis `(x, u)`,

```text
[        G                    H          ]
[ k2 - k2*G - k1*CG    1 - k2*H - k1*CH  ]
```

e também a malha fechada real em `(x, v)`, conferindo se os autovalores coincidem com os polos desejados.

### Resultados de referência (Lista 4)

| Questão | Polos | K̂ | k2 | k1 |
|---|---|---|---|---|
| Q1 c) | 0,5 ± 0,2i ; −0,1 | [−0,5047 −0,4374 −0,4679] | [2,1576  1,5298] | −0,2523 |
| Q2 | ±0,5 ± 0,5i | [−3,1562 −4,5781 0 −1] | [1,3698  1,737  1,4219] | 0,1042 |

Na Q2, a resolução anota k1 = 0,1049. O valor exato é 5/48 ≈ 0,1042, provavelmente um erro de digitação.

---

### 6.4. Seguidor discreto — Convenção clássica

### Matriz aumentada

```text
     [ 1  C ]
Aa = [      ]
     [ 0  G ]
```

### Ganho aumentado

```text
Ka = -[0  ...  1] * inv(Wa) * qc(Aa)
```

### Lei de controle

```text
u = k1*xi + K2*x
```

### Matriz de malha fechada

```text
Amf = Aa + Ba*Ka
```

### Verificação dos resultados

Em todos os casos, o aplicativo reconstrói a matriz real de malha fechada e verifica se os polos obtidos coincidem com os polos desejados.

---

## 📝 Entrada de dados

### Matrizes

As matrizes são preenchidas em células editáveis.

São aceitas expressões como:

```text
0.5
0,5
1/3
-2*pi
sqrt(2)
1e-3
2^3
```

### Polos desejados

Exemplo de polos reais e complexos:

```text
-2+1i, -2-1i, -10
```

Também é possível utilizar:

```text
-2±1i
```

O aplicativo interpreta automaticamente o par conjugado.

Os polos complexos devem aparecer em pares conjugados para projetos com matrizes e ganhos reais.

---

## 📂 Exemplos resolvidos

A aba **Exemplos** disponibiliza questões das Listas 1, 2, 3 e 4 da disciplina. A Lista 3 corresponde ao *3º Exercício da 3ª Unidade* e a Lista 4 ao *4º Exercício da 3ª Unidade*.

Os dados podem ser carregados diretamente nos módulos para acompanhar o desenvolvimento dos cálculos.

---

## 📄 Exportação dos resultados

Cada resolução pode ser exportada nos formatos:

- `.html` — página autônoma com **o nome do(a) aluno(a)** no cabeçalho e a solução completa (digite o nome no campo acima do botão; o botão fica ativo depois disso). Tem botão para imprimir/salvar em PDF. As fórmulas são desenhadas pelo KaTeX via internet.
- `.tex` — documento LaTeX.
- `.md` — documento Markdown.

Os arquivos LaTeX podem ser compilados utilizando:

```bash
pdflatex arquivo.tex
```

---

## 💻 Como executar localmente

### 1. Instalar as dependências

```bash
pip install -r requirements.txt
```

### 2. Executar o aplicativo

```bash
streamlit run app.py
```

### 3. Acessar no navegador

Normalmente, o Streamlit disponibiliza o aplicativo em:

```text
http://localhost:8501
```

---

## ☁️ Publicação no Streamlit Community Cloud

1. Envie os arquivos do projeto para um repositório no GitHub.
2. Acesse [Streamlit Community Cloud](https://streamlit.io/cloud).
3. Crie um novo aplicativo.
4. Selecione o repositório do projeto.
5. Informe `app.py` como arquivo principal.
6. Realize a publicação.

Os arquivos Python devem permanecer na mesma pasta para que as importações funcionem corretamente.

---

## 🗂️ Estrutura do projeto

```text
controle_app/
├── app.py
├── exemplos.py
├── latex.py
├── modulos.py
├── nucleo.py
├── requirements.txt
├── README.md
└── tests/
    └── test_nucleo.py
```

### Descrição dos arquivos

| Arquivo | Função |
|---|---|
| `app.py` | Interface gráfica Streamlit |
| `nucleo.py` | Álgebra linear, Ackermann, discretização, formas canônicas, seguidor e parsers |
| `modulos.py` | Montagem das resoluções passo a passo |
| `latex.py` | Formatação matemática e exportação |
| `exemplos.py` | Exercícios e exemplos das listas |
| `requirements.txt` | Dependências Python |
| `tests/test_nucleo.py` | Testes automatizados |

---

## 🧪 Testes

Para executar os testes do núcleo:

```bash
python -m pytest -q
```

---

## 🎓 Finalidade acadêmica

Este aplicativo foi desenvolvido como ferramenta de apoio ao estudo de **Projeto de Sistemas de Controle**, permitindo visualizar os procedimentos matemáticos envolvidos na análise e no projeto de sistemas de controle.

O objetivo é facilitar a compreensão dos métodos por meio de resoluções detalhadas, cálculos intermediários e verificações numéricas.
