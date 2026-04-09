from sage.all import *
import hashlib
import secrets

def int_to_bits(x, length):
    '''bin returns binary representation of number x using r bits'''
    return [int(i) for i in bin(x)[2:].zfill(length)]

def xor_bytes(a, b):
    '''XOR for two byte strings'''
    val_a = int.from_bytes(a, 'big')
    val_b = int.from_bytes(b, 'big')
    return (val_a ^ val_b).to_bytes(len(a), 'big')

def prg(seed):
    '''
    Pseudo-Random Generator.
    Расширяет seed (например, 16 байт) в 2 * (16 байт + 1 байт)
    Для простоты используем SHAKE или Blake2. 
    Пусть размер блока (lambda) = 16 байт (128 бит) для скорости.
    '''
    # Используем SHAKE128 из hashlib (Python 3.6+)
    # Генерируем достаточно байт для: v_left, t_left, v_right, t_right
    # 16 + 1 + 16 + 1 = 34 байта
    h = hashlib.shake_128(seed)
    out = h.digest(34) 
    
    v_left = out[0:16]
    t_left = out[16] & 1
    
    v_right = out[17:33]
    t_right = out[33] & 1
    
    return v_left, t_left, v_right, t_right

def gen_root(seed):
    '''Генерирует корень. Используем PRG для единообразия'''
    v_left, t_left, _, _ = prg(seed)
    return v_left, t_left


def gen_descendants(v, t, cw):
    '''
    Генерирует потомков.
    cw = [cw_v_left, cw_t_left, cw_v_right, cw_t_right]
    '''
    v_L, t_L, v_R, t_R = prg(v)

    if t == 1:
        v_L = xor_bytes(v_L, cw[0])
        t_L = t_L ^ cw[1]
        
        v_R = xor_bytes(v_R, cw[2])
        t_R = t_R ^ cw[3]

    return v_L, t_L, v_R, t_R

def find_cw_at_ith_level(v_a, t_a, v_b, t_b, direction_bit):
    '''
    Вычисляет Correction Word для текущего уровня.
    direction_bit: 0 (Left is keep-path), 1 (Right is keep-path)
    '''
    va_L, ta_L, va_R, ta_R = prg(v_a)
    vb_L, tb_L, vb_R, tb_R = prg(v_b)
    
    cw_v_L = xor_bytes(va_L, vb_L)
    cw_t_L = ta_L ^ tb_L
    
    cw_v_R = xor_bytes(va_R, vb_R)
    cw_t_R = ta_R ^ tb_R
    
    if direction_bit == 0:
        cw_t_L = cw_t_L ^ 1 
    else:
        cw_t_R = cw_t_R ^ 1

    return [cw_v_L, cw_t_L, cw_v_R, cw_t_R] 

def hash_to_field(seed, Field):
    '''Превращает байтовый seed в элемент поля'''
    h = hashlib.shake_128(seed).digest(64) 
    val_int = int.from_bytes(h, 'big')
    
    return Field(val_int)

def Gen_Payload(depth, target_index, beta, Field):
    '''
    Генерирует ключи, которые на выходе дают элемент поля.
    beta: целевое значение (payload) в поле Field
    '''
    seed_a = secrets.token_bytes(32)
    v_a, t_a = gen_root(seed_a)
    
    while True:
        seed_b = secrets.token_bytes(32)
        v_b, t_b = gen_root(seed_b)
        if t_a != t_b:
            break
            
    v_a, t_a = gen_root(seed_a)
    v_b, t_b = gen_root(seed_b)
    
    path_bits = int_to_bits(target_index, depth)
    CW_list = []
    
    for i in range(depth):
        keep_direction = path_bits[i]
        cw = find_cw_at_ith_level(v_a, t_a, v_b, t_b, keep_direction)
        CW_list.append(cw)
        
        v_a_L, t_a_L, v_a_R, t_a_R = gen_descendants(v_a, t_a, cw)
        v_b_L, t_b_L, v_b_R, t_b_R = gen_descendants(v_b, t_b, cw)
        
        if keep_direction == 0:
            v_a, t_a = v_a_L, t_a_L
            v_b, t_b = v_b_L, t_b_L
        else:
            v_a, t_a = v_a_R, t_a_R
            v_b, t_b = v_b_R, t_b_R
            
    # Вычисление CW_payload для листьев
    y_a = hash_to_field(v_a, Field)
    y_b = hash_to_field(v_b, Field)
    
    # Нам нужно, чтобы Eval_A - Eval_B = beta
    # Eval(v, t) = hash(v) + t * CW_payload
    
    if t_a == 1:
        # (y_a + CW) - y_b = beta
        cw_payload = beta - y_a + y_b
    else: # t_b == 1
        # y_a - (y_b + CW) = beta
        cw_payload = y_a - y_b - beta
        
    return (seed_a, CW_list, cw_payload), (seed_b, CW_list, cw_payload)

def eval_tree_payload(key, x, depth, Field):
    '''
    Вычисляет значение в точке x как элемент поля.
    key: (seed, CW_list, cw_payload)
    '''
    seed, CW_list, cw_payload = key
    v, t = gen_root(seed)
    path_bits = int_to_bits(x, depth)

    for i in range(depth):
        v_L, t_L, v_R, t_R = gen_descendants(v, t, CW_list[i])
        if path_bits[i] == 0:
            v, t = v_L, t_L
        else:
            v, t = v_R, t_R

    leaf_val = hash_to_field(v, Field)
    
    if t == 1:
        leaf_val += cw_payload
        
    return leaf_val

def trees_info(F, depth, target, target_idx):
    for i in range(depth+1):
        l = []
        for j in range(2**i):
            l.append(compute_at_i_mod(F, seed_a, CW, j, i))
        print(l)
    
    print('##########################')
    
    for i in range(depth+1):
        l = []
        for j in range(2**i):
            l.append(compute_at_i_mod(F, seed_b, CW, j, i))
        print(l)
    
    print('##########################')
    for i in range(depth+1):
        l = []
        for j in range(2**i):
            l.append(compute_at_i_mod(F, seed_a, CW, j, i) - compute_at_i_mod(F, seed_b, CW, j, i))
        print(l)
