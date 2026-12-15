import numpy as np

# Margem de erro / parâmetros de execução
ALFA = 2.0              # 1.0, 2.0, ou valor alto para aproximar max-min
TOLERANCIA_GRAD = 1e-7  # Margem de erro da norma do gradiente
PENALIDADE_RHO = 1e6    # Quanto maior, menor a violação permitida nas restrições
MAX_ITERACOES = 500


def objetivo_e_gradiente(x, A_restr, b_restr, alfa=ALFA, rho=PENALIDADE_RHO):
    if np.any(x <= 1e-12):
        return np.inf, np.zeros_like(x)

    # -U_alfa(x) e seu gradiente
    if np.isclose(alfa, 1.0):
        f = -np.sum(np.log(x))
        grad = -1.0 / x
    else:
        f = -np.sum((x ** (1.0 - alfa)) / (1.0 - alfa))
        grad = -(x ** (-alfa))

    # Penalidade quadrática para A_restr @ x <= b_restr
    violacao = A_restr @ x - b_restr
    ativas = violacao > 0.0
    if np.any(ativas):
        v_ativas = violacao[ativas]
        f += 0.5 * rho * np.sum(v_ativas ** 2)
        grad += rho * (A_restr[ativas].T @ v_ativas)

    return f, grad


def quase_newton_sr1(
    vetor_x0,
    funcao_gradiente,
    max_iteracoes=MAX_ITERACOES,
    tolerancia=TOLERANCIA_GRAD,
):
    n_vars = vetor_x0.size
    matriz_identidade = np.eye(n_vars)
    matriz_B = matriz_identidade.copy()

    vetor_x = vetor_x0.astype(float).copy()
    valor_f, vetor_gradiente = funcao_gradiente(vetor_x)

    for iteracao in range(1, max_iteracoes + 1):
        if np.linalg.norm(vetor_gradiente) < tolerancia:
            return vetor_x, iteracao - 1, np.linalg.norm(vetor_gradiente)

        try:
            vetor_direcao = np.linalg.solve(matriz_B, -vetor_gradiente)
        except np.linalg.LinAlgError:
            vetor_direcao = None

        if vetor_direcao is None or vetor_gradiente @ vetor_direcao >= 0:
            matriz_B = matriz_identidade.copy()
            vetor_direcao = -vetor_gradiente

        inclinacao = vetor_gradiente @ vetor_direcao
        passo = 1.0
        for _ in range(30):
            f_teste, _ = funcao_gradiente(vetor_x + passo * vetor_direcao)
            if np.isfinite(f_teste) and f_teste <= valor_f + 1e-4 * passo * inclinacao:
                break
            passo *= 0.5

        vetor_x_novo = vetor_x + passo * vetor_direcao
        valor_f_novo, vetor_gradiente_novo = funcao_gradiente(vetor_x_novo)

        vetor_s = vetor_x_novo - vetor_x
        vetor_y = vetor_gradiente_novo - vetor_gradiente
        vetor_r = vetor_y - matriz_B @ vetor_s
        denominador = vetor_r @ vetor_s

        if abs(denominador) > 1e-8 * np.linalg.norm(vetor_r) * np.linalg.norm(vetor_s):
            matriz_B = matriz_B + np.outer(vetor_r, vetor_r) / denominador

        vetor_x, valor_f, vetor_gradiente = vetor_x_novo, valor_f_novo, vetor_gradiente_novo

    return vetor_x, max_iteracoes, np.linalg.norm(vetor_gradiente)


if __name__ == "__main__":
    # 1. Base: sistema ativo A @ x = b  (x1 + x2 = 10  e  x1 + x3 = 5)
    A = np.array([
        [1.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
    ], dtype=float)
    b = np.array([10.0, 5.0], dtype=float)

    # 2. Passa de A @ x = b para desigualdades A_restr @ x <= b_restr
    #    - enlaces em <= : A @ x <= b
    #    - não negatividade (x >= 0  <=>  -x <= 0): -I_3 abaixo de A e 0 abaixo de b
    A_restr = np.vstack([A, -np.eye(A.shape[1])])
    b_restr = np.concatenate([b, np.zeros(A.shape[1])])

    # Pontos iniciais [x1, x2, x3]
    x0_casos = np.array([
        [1.0, 4.0, 2.0],
        [2.0, 5.0, 1.5],
        [0.1, 0.1, 0.1],
    ], dtype=float)

    for idx, x0 in enumerate(x0_casos):
        x_otimo, iters, norma_grad = quase_newton_sr1(
            vetor_x0=x0,
            funcao_gradiente=lambda x: objetivo_e_gradiente(
                x, A_restr=A_restr, b_restr=b_restr, alfa=ALFA, rho=PENALIDADE_RHO
            ),
            max_iteracoes=MAX_ITERACOES,
            tolerancia=TOLERANCIA_GRAD,
        )
        violacoes = A_restr @ x_otimo - b_restr
        print(f"Caso {idx + 1} | x0 = {x0} -> x* = {np.round(x_otimo, 4)}")
        print(f"  iters = {iters} | ||grad|| = {norma_grad:.2e} | max_viol = {np.max(violacoes):.2e}")