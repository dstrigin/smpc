from sage.all import *

def matrix_scalar_product(A, B):
    if A.nrows() != B.nrows() or A.ncols() != B.ncols():
        raise ValueError("matrices should be of identical shape")
    return sum((A[i,j] * B[i,j]) for i in range(A.nrows()) for j in range(A.ncols()))

def field_matrix(F, gamma, theta, n, m):
    res = matrix(F, n, m)
    for i in range(n):
        for j in range(m):
            res[i, j] = gamma**i * theta**j

    return res

def convert_FG_to_F(F, element, n, m, l, h):
    '''
    Метод для конвертации элемента группового кольца в элемент группы.
    Групповое кольцо должно быть в виде FG, где G = Z_n x Z_m. Элементом группового кольца
    в таком случае будет матрица в виде чисел из F (т.н. коэффициентов).

    Требование к параметрам:
    0 <= l < n; 0 <= h < m
    '''
    if not((l >= 0 and l < n) or (h >= 0 and h < m)):
        raise ValueError('параметры не соответствуют ожидаемым')
    
    gen = F.multiplicative_generator()

    q = F.order()
    n_root = gen**((q - 1) / n)
    m_root = gen**((q - 1) / m)

    B = field_matrix(F, n_root**l, m_root**h, n, m)
    return matrix_scalar_product(element, B)
