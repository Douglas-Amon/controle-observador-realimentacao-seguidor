<div align="center">

# 🎛️ Bancada de Controle

**Resolução passo a passo de exercícios de Projeto de Sistemas de Controle no espaço de estados**

*DCA3701 · Projeto de Sistemas de Controle · UFRN*

<br>

<a href="https://controle-observador-realimentacao-seguidor-zrjvb3jpcwp8ongeqvo.streamlit.app/">
  <img src="https://img.shields.io/badge/▶_ABRIR_O_APLICATIVO-Streamlit-FF4B4B?style=for-the-badge&logo=streamlit&logoColor=white&labelColor=262730" alt="Abrir o aplicativo no Streamlit" height="48">
</a>

### 👉 [**Abrir o aplicativo**](https://controle-observador-realimentacao-seguidor-zrjvb3jpcwp8ongeqvo.streamlit.app/) 👈

<br>

![Python](https://img.shields.io/badge/Python-3-3776AB?logo=python&logoColor=white)
![Streamlit](https://img.shields.io/badge/Streamlit-1.36%2B-FF4B4B?logo=streamlit&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-013243?logo=numpy&logoColor=white)
![SymPy](https://img.shields.io/badge/SymPy-3B5526?logo=sympy&logoColor=white)

</div>

---

## 📖 Sumário

- [Sobre](#-sobre)
- [Módulos](#-módulos)
- [Fórmulas e convenções](#-fórmulas-e-convenções)
  - [1 · Análise](#1--análise)
  - [2 · Realimentação de estados](#2--realimentação-de-estados)
  - [3 · Observador de estados](#3--observador-de-estados)
  - [4 · Discretização](#4--discretização)
  - [5 · Formas canônicas](#5--formas-canônicas)
  - [6 · Seguidor de referência](#6--seguidor-de-referência)
- [Como digitar os valores](#️-como-digitar-os-valores)
- [Exemplos das listas](#-exemplos-das-listas)
- [Exportação](#-exportação)
- [Executar localmente](#-executar-localmente)
- [Estrutura do projeto](#️-estrutura-do-projeto)

---

## 💡 Sobre

O aplicativo resolve os exercícios da disciplina **mostrando cada etapa**: matrizes intermediárias, polinômios, inversas, ganhos e a verificação final dos polos. As fórmulas e a notação seguem o **formulário** e a **apostila** da disciplina.

- ✅ Passo a passo com fórmulas renderizadas em LaTeX
- ✅ Verificação automática: o app reconstrói a malha fechada e confere os polos
- ✅ Exemplos das Listas 1 a 4 prontos para carregar
- ✅ Exportação da resolução em HTML (com nome do aluno), LaTeX e Markdown

---

## 🧩 Módulos

| | Módulo | O que calcula |
|:-:|---|---|
| 🔬 | **1 · Análise** | Polinômio característico (Faddeev–LeVerrier), polos, estabilidade, controlabilidade e observabilidade |
| 🎯 | **2 · Realimentação de estados** | Ganho $K$ por Ackermann e verificação da malha fechada |
| 👁️ | **3 · Observador de estados** | Ganho $L$ por Ackermann (dual) e verificação de $A - LC$ |
| ⏱️ | **4 · Discretização** | Matrizes $G$ e $H$ pela transformada de Laplace |
| 🔄 | **5 · Formas canônicas** | Formas controlável e observável, a partir da FT ou por similaridade |
| 🎛️ | **6 · Seguidor de referência** | Seguidor para degrau, contínuo e discreto |

Análise, realimentação, observador e seguidor aceitam sistemas **contínuos** (plano $s$) ou **discretos** (plano $z$).

---

## 📐 Fórmulas e convenções

### 1 · Análise

```math
W_c = \begin{bmatrix} B & AB & \cdots & A^{n-1}B \end{bmatrix}
\qquad
W_o = \begin{bmatrix} C \\ CA \\ \vdots \\ CA^{n-1} \end{bmatrix}
```

Controlável se $\mathrm{posto}(W_c) = n$ e observável se $\mathrm{posto}(W_o) = n$. Estável se todos os polos têm parte real negativa (contínuo) ou módulo menor que 1 (discreto).

---

### 2 · Realimentação de estados

Lei de controle $u = Kx$, malha fechada $A + BK$:

```math
K = -\begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} W_c^{-1}\, q_c(A)
```

---

### 3 · Observador de estados

Dinâmica do erro $\dot{\tilde x} = (A - LC)\,\tilde x$:

```math
L = q_o(A)\, W_o^{-1} \begin{bmatrix} 0 \\ \vdots \\ 0 \\ 1 \end{bmatrix}
```

---

### 4 · Discretização

Mesmo método do formulário (transformada de Laplace), feito simbolicamente com SymPy:

```math
e^{At} = \mathcal{L}^{-1}\left\{ (sI - A)^{-1} \right\},
\qquad
G = e^{AT},
\qquad
H = \left( \int_0^T e^{A\tau}\, d\tau \right) B
```

O resultado é conferido com a exponencial numérica da matriz.

> [!NOTE]
> Se os polos não têm forma fechada simples (fator de grau maior que 2) ou a ordem passa de 4, o app avisa e usa a exponencial da matriz aumentada:

```math
\exp\left(T \begin{bmatrix} A & B \\ 0 & 0 \end{bmatrix}\right) = \begin{bmatrix} G & H \\ 0 & I \end{bmatrix}
```

---

### 5 · Formas canônicas

Para $G(s) = \dfrac{\beta_1 s^{n-1} + \cdots + \beta_n}{s^n + \alpha_1 s^{n-1} + \cdots + \alpha_n}$:

**Forma canônica controlável**

```math
A = \begin{bmatrix} 0 & 1 & \cdots & 0 \\ \vdots & & \ddots & \vdots \\ 0 & 0 & \cdots & 1 \\ -\alpha_n & -\alpha_{n-1} & \cdots & -\alpha_1 \end{bmatrix},
\qquad
B = \begin{bmatrix} 0 \\ \vdots \\ 0 \\ 1 \end{bmatrix},
\qquad
C = \begin{bmatrix} \beta_n & \beta_{n-1} & \cdots & \beta_1 \end{bmatrix}
```

**Forma canônica observável**

```math
A = \begin{bmatrix} 0 & \cdots & 0 & -\alpha_n \\ 1 & \cdots & 0 & -\alpha_{n-1} \\ \vdots & \ddots & & \vdots \\ 0 & \cdots & 1 & -\alpha_1 \end{bmatrix},
\qquad
B = \begin{bmatrix} \beta_n \\ \beta_{n-1} \\ \vdots \\ \beta_1 \end{bmatrix},
\qquad
C = \begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix}
```

A partir de $(A, B, C)$, a forma controlável é obtida por similaridade (Ogata), com $T = (W_c \hat W)^{-1}$, $\tilde A = TAT^{-1}$, $\tilde B = TB$ e $\tilde C = CT^{-1}$.

---

### 6 · Seguidor de referência

#### 🟢 Discreto — convenção UFRN (formulário da Lista 4 / apostila §7.18)

> [!TIP]
> Essa é a convenção das resoluções da Lista 4. As etapas do app têm os mesmos nomes da resolução: *Matrizes do sistema auxiliar → Matriz de controlabilidade e inversa → Polinômio característico desejado → Ganho auxiliar → Matriz M e inversa → Ganhos finais*.

**Lei de controle** (eq. 7.44):

```math
v(k) = v(k-1) + r(k) - y(k),
\qquad
u(k) = -k_2\, x(k) + k_1\, v(k)
```

$k_2$ é o ganho dos estados (vetor linha) e $k_1$ é o ganho do integrador $v$ (escalar).

**Sistema auxiliar**, com $x_e(k) = x(k) - x(\infty)$ e $u_e(k) = u(k) - u(\infty)$:

```math
\begin{bmatrix} x_e(k+1) \\ u_e(k+1) \end{bmatrix}
=
\underbrace{\begin{bmatrix} G & H \\ 0 & 0 \end{bmatrix}}_{\hat G}
\begin{bmatrix} x_e(k) \\ u_e(k) \end{bmatrix}
+
\underbrace{\begin{bmatrix} 0 \\ 1 \end{bmatrix}}_{\hat H} w(k)
```

**Ganho auxiliar** e **ganhos finais**:

```math
\hat K = -\begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} W_c(\hat G)^{-1}\, q_c(\hat G)
```

```math
M = \begin{bmatrix} G - I & H \\ CG & CH \end{bmatrix},
\qquad
\begin{bmatrix} k_2 & k_1 \end{bmatrix} = \left[ -\hat K + \begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} \right] M^{-1}
```

> [!IMPORTANT]
> **Sobre o sinal de $\hat K$.** No formulário, a fórmula dos ganhos aparece como $[\hat K + [0\ 1]]\,M^{-1}$, escrita para o $\hat K$ da apostila, que não tem o sinal negativo. Com o $\hat K$ do formulário (já negativo), ele entra com o sinal trocado. É essa conta que reproduz os números da resolução. Somar o $\hat K$ negativo direto leva a polos errados.

**Resultados de referência (Lista 4):**

| Questão | Polos | $\hat K$ | $k_2$ | $k_1$ |
|---|---|---|---|---|
| Q1 c) | $0{,}5 \pm 0{,}2i$; $-0{,}1$ | $[-0{,}5047\ \ -0{,}4374\ \ -0{,}4679]$ | $[2{,}1576\ \ 1{,}5298]$ | $-0{,}2523$ |
| Q2 | $\pm 0{,}5 \pm 0{,}5i$ | $[-3{,}1562\ \ -4{,}5781\ \ 0\ \ -1]$ | $[1{,}3698\ \ 1{,}737\ \ 1{,}4219]$ | $0{,}1042$ |

> [!NOTE]
> Na Q2 a resolução anota $k_1 = 0{,}1049$. O valor exato é $5/48 \approx 0{,}1042$, provavelmente um erro de digitação.

O app confere o resultado pelos autovalores da matriz da eq. (7.46):

```math
\begin{bmatrix} G & H \\ k_2 - k_2 G - k_1 CG & 1 - k_2 H - k_1 CH \end{bmatrix}
```

<details>
<summary><b>🔵 Contínuo — convenção UFRN</b></summary>

<br>

Erro $e = y - r$, estados aumentados $(\xi, x)$ com $\dot\xi = e$:

```math
A_a = \begin{bmatrix} 0 & C \\ 0 & A \end{bmatrix},
\qquad
B_a = \begin{bmatrix} 0 \\ B \end{bmatrix},
\qquad
K_a = \begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} W_a^{-1}\, q_c(A_a) = \begin{bmatrix} k_1 & K_2 \end{bmatrix}
```

```math
u(t) = -k_1 \int_0^t e(\tau)\, d\tau - K_2\, x(t),
\qquad
\text{malha fechada: } A_a - B_a K_a
```

</details>

<details>
<summary><b>⚪ Contínuo — convenção Ogata (alternativa)</b></summary>

<br>

Mesmas $A_a$ e $B_a$, com o sinal negativo do Ackermann clássico:

```math
K_a = -\begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} W_a^{-1}\, q_c(A_a),
\qquad
u(t) = k_1 \int_0^t e(\tau)\, d\tau + K_2\, x(t),
\qquad
\text{malha fechada: } A_a + B_a K_a
```

</details>

<details>
<summary><b>⚪ Discreto — convenção clássica (alternativa)</b></summary>

<br>

```math
\xi(k+1) = \xi(k) + y(k) - r(k),
\qquad
A_a = \begin{bmatrix} 1 & C \\ 0 & G \end{bmatrix},
\qquad
B_a = \begin{bmatrix} 0 \\ H \end{bmatrix}
```

```math
K_a = -\begin{bmatrix} 0 & \cdots & 0 & 1 \end{bmatrix} W_a^{-1}\, q_c(A_a),
\qquad
u(k) = k_1\, \xi(k) + K_2\, x(k)
```

</details>

---

## ⌨️ Como digitar os valores

**Matrizes:** células editáveis que aceitam números e expressões.

| Você digita | Significa |
|---|---|
| `0.5` ou `0,5` | 0,5 |
| `1/3` | 0,3333… |
| `-2*pi`, `sqrt(2)` | constantes e funções |
| `exp(-1)`, `1-exp(-1)` | valores exatos (como $e^{-1}$) |
| `1e-3`, `2^3` | notação científica e potência |

**Polos desejados:** separados por vírgula.

| Você digita | Polos |
|---|---|
| `-2+1i, -2-1i, -10` | $-2 \pm i$ e $-10$ |
| `-2±1i, -10` | o mesmo (o `±` gera o par conjugado) |

> [!WARNING]
> Polos complexos precisam vir em pares conjugados para que os ganhos sejam reais.

---

## 📚 Exemplos das listas

A aba **📚 Exemplos das listas** carrega o exercício no módulo certo, já preenchido:

| Lista | Conteúdo | Exemplos |
|---|---|:-:|
| Lista 1 · 1º Exercício | Análise, realimentação, observador, formas canônicas | 9 |
| Lista 2 · 2º Exercício | Formas canônicas e seguidor de referência contínuo | 7 |
| Lista 3 · 3º Exercício da 3ª Unidade | Análise, realimentação e observador discretos; discretização | 6 |
| Lista 4 · 4º Exercício da 3ª Unidade | Forma canônica, $G$ e $H$, seguidor de referência discreto | 4 |

---

## 📄 Exportação

Cada resolução pode ser baixada como:

| Formato | Conteúdo |
|---|---|
| `.html` | Página completa com o **nome do(a) aluno(a)** no cabeçalho e botão para imprimir ou salvar em PDF. As fórmulas usam KaTeX, que é carregado da internet. |
| `.tex` | Documento LaTeX (compile com `pdflatex arquivo.tex`) |
| `.md` | Documento Markdown |

> O botão do HTML só fica ativo depois que o nome é digitado.

---

## 💻 Executar localmente

```bash
pip install -r requirements.txt
streamlit run app.py
```

O app abre em <http://localhost:8501>.

**Testes:**

```bash
python -m pytest -q
```

<details>
<summary><b>☁️ Publicar no Streamlit Community Cloud</b></summary>

<br>

1. Envie o projeto para um repositório no GitHub.
2. Acesse [share.streamlit.io](https://share.streamlit.io) e crie um novo app.
3. Escolha o repositório e informe `app.py` como arquivo principal.
4. Publique. A cada commit na branch, o app é atualizado.

</details>

---

## 🗂️ Estrutura do projeto

```text
.
├── app.py             # Interface Streamlit
├── nucleo.py          # Álgebra linear, Ackermann, discretização, formas canônicas, seguidor, parsers
├── modulos.py         # Montagem das resoluções passo a passo
├── latex.py           # Formatação matemática e exportação (HTML, LaTeX, Markdown)
├── exemplos.py        # Exercícios das Listas 1 a 4
├── test_nucleo.py     # Testes automatizados (pytest)
├── requirements.txt   # streamlit, numpy, pandas, sympy
└── .devcontainer/     # Ambiente para Codespaces
```

---

<div align="center">

🎓 Ferramenta de apoio ao estudo de **Projeto de Sistemas de Controle**: o objetivo é deixar visível cada passo dos métodos, das matrizes intermediárias até a verificação dos polos.

<br>

<a href="https://controle-observador-realimentacao-seguidor-zrjvb3jpcwp8ongeqvo.streamlit.app/">
  <img src="https://img.shields.io/badge/▶_ABRIR_O_APLICATIVO-Streamlit-FF4B4B?style=for-the-badge&logo=streamlit&logoColor=white&labelColor=262730" alt="Abrir o aplicativo no Streamlit" height="40">
</a>

</div>
