#!/usr/bin/env python3
"""Self-contained ITVB 2001 Hall-symbol decoder for all 230 3D space groups.
Refuses -O / PYTHONOPTIMIZE with exit code 2.
"""
import os, re, sys
if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden.\n")
    sys.exit(2)

from fractions import Fraction as Q
from collections import Counter

# (number, setting_code, hm_ascii, hall_symbol) — ITVB 2001 Table A1.4.2.7
ITVB_230 = [
    (1, '', 'P_1', 'p_1'),
    (2, '', 'P_-1', '-p_1'),
    (3, 'b', 'P_1_2_1', 'p_2y'),
    (4, 'b', 'P_1_21_1', 'p_2yb'),
    (5, 'b1', 'C_1_2_1', 'c_2y'),
    (6, 'b', 'P_1_m_1', 'p_-2y'),
    (7, 'b1', 'P_1_c_1', 'p_-2yc'),
    (8, 'b1', 'C_1_m_1', 'c_-2y'),
    (9, 'b1', 'C_1_c_1', 'c_-2yc'),
    (10, 'b', 'P_1_2/m_1', '-p_2y'),
    (11, 'b', 'P_1_21/m_1', '-p_2yb'),
    (12, 'b1', 'C_1_2/m_1', '-c_2y'),
    (13, 'b1', 'P_1_2/c_1', '-p_2yc'),
    (14, 'b1', 'P_1_21/c_1', '-p_2ybc'),
    (15, 'b1', 'C_1_2/c_1', '-c_2yc'),
    (16, '', 'P_2_2_2', 'p_2_2'),
    (17, '', 'P_2_2_21', 'p_2c_2'),
    (18, '', 'P_21_21_2', 'p_2_2ab'),
    (19, '', 'P_21_21_21', 'p_2ac_2ab'),
    (20, '', 'C_2_2_21', 'c_2c_2'),
    (21, '', 'C_2_2_2', 'c_2_2'),
    (22, '', 'F_2_2_2', 'f_2_2'),
    (23, '', 'I_2_2_2', 'i_2_2'),
    (24, '', 'I_21_21_21', 'i_2b_2c'),
    (25, '', 'P_m_m_2', 'p_2_-2'),
    (26, '', 'P_m_c_21', 'p_2c_-2'),
    (27, '', 'P_c_c_2', 'p_2_-2c'),
    (28, '', 'P_m_a_2', 'p_2_-2a'),
    (29, '', 'P_c_a_21', 'p_2c_-2ac'),
    (30, '', 'P_n_c_2', 'p_2_-2bc'),
    (31, '', 'P_m_n_21', 'p_2ac_-2'),
    (32, '', 'P_b_a_2', 'p_2_-2ab'),
    (33, '', 'P_n_a_21', 'p_2c_-2n'),
    (34, '', 'P_n_n_2', 'p_2_-2n'),
    (35, '', 'C_m_m_2', 'c_2_-2'),
    (36, '', 'C_m_c_21', 'c_2c_-2'),
    (37, '', 'C_c_c_2', 'c_2_-2c'),
    (38, '', 'A_m_m_2', 'a_2_-2'),
    (39, '', 'A_b_m_2', 'a_2_-2b'),
    (40, '', 'A_m_a_2', 'a_2_-2a'),
    (41, '', 'A_b_a_2', 'a_2_-2ab'),
    (42, '', 'F_m_m_2', 'f_2_-2'),
    (43, '', 'F_d_d_2', 'f_2_-2d'),
    (44, '', 'I_m_m_2', 'i_2_-2'),
    (45, '', 'I_b_a_2', 'i_2_-2c'),
    (46, '', 'I_m_a_2', 'i_2_-2a'),
    (47, '', 'P_m_m_m', '-p_2_2'),
    (48, '1', 'P_n_n_n:1', 'p_2_2_-1n'),
    (49, '', 'P_c_c_m', '-p_2_2c'),
    (50, '1', 'P_b_a_n:1', 'p_2_2_-1ab'),
    (51, '', 'P_m_m_a', '-p_2a_2a'),
    (52, '', 'P_n_n_a', '-p_2a_2bc'),
    (53, '', 'P_m_n_a', '-p_2ac_2'),
    (54, '', 'P_c_c_a', '-p_2a_2ac'),
    (55, '', 'P_b_a_m', '-p_2_2ab'),
    (56, '', 'P_c_c_n', '-p_2ab_2ac'),
    (57, '', 'P_b_c_m', '-p_2c_2b'),
    (58, '', 'P_n_n_m', '-p_2_2n'),
    (59, '1', 'P_m_m_n:1', 'p_2_2ab_-1ab'),
    (60, '', 'P_b_c_n', '-p_2n_2ab'),
    (61, '', 'P_b_c_a', '-p_2ac_2ab'),
    (62, '', 'P_n_m_a', '-p_2ac_2n'),
    (63, '', 'C_m_c_m', '-c_2c_2'),
    (64, '', 'C_m_c_a', '-c_2ac_2'),
    (65, '', 'C_m_m_m', '-c_2_2'),
    (66, '', 'C_c_c_m', '-c_2_2c'),
    (67, '', 'C_m_m_a', '-c_2a_2'),
    (68, '1', 'C_c_c_a:1', 'c_2_2_-1ac'),
    (69, '', 'F_m_m_m', '-f_2_2'),
    (70, '1', 'F_d_d_d:1', 'f_2_2_-1d'),
    (71, '', 'I_m_m_m', '-i_2_2'),
    (72, '', 'I_b_a_m', '-i_2_2c'),
    (73, '', 'I_b_c_a', '-i_2b_2c'),
    (74, '', 'I_m_m_a', '-i_2b_2'),
    (75, '', 'P_4', 'p_4'),
    (76, '', 'P_41', 'p_4w'),
    (77, '', 'P_42', 'p_4c'),
    (78, '', 'P_43', 'p_4cw'),
    (79, '', 'I_4', 'i_4'),
    (80, '', 'I_41', 'i_4bw'),
    (81, '', 'P_-4', 'p_-4'),
    (82, '', 'I_-4', 'i_-4'),
    (83, '', 'P_4/m', '-p_4'),
    (84, '', 'P_42/m', '-p_4c'),
    (85, '1', 'P_4/n:1', 'p_4ab_-1ab'),
    (86, '1', 'P_42/n:1', 'p_4n_-1n'),
    (87, '', 'I_4/m', '-i_4'),
    (88, '1', 'I_41/a:1', 'i_4bw_-1bw'),
    (89, '', 'P_4_2_2', 'p_4_2'),
    (90, '', 'P_4_21_2', 'p_4ab_2ab'),
    (91, '', 'P_41_2_2', 'p_4w_2c'),
    (92, '', 'P_41_21_2', 'p_4abw_2nw'),
    (93, '', 'P_42_2_2', 'p_4c_2'),
    (94, '', 'P_42_21_2', 'p_4n_2n'),
    (95, '', 'P_43_2_2', 'p_4cw_2c'),
    (96, '', 'P_43_21_2', 'p_4nw_2abw'),
    (97, '', 'I_4_2_2', 'i_4_2'),
    (98, '', 'I_41_2_2', 'i_4bw_2bw'),
    (99, '', 'P_4_m_m', 'p_4_-2'),
    (100, '', 'P_4_b_m', 'p_4_-2ab'),
    (101, '', 'P_42_c_m', 'p_4c_-2c'),
    (102, '', 'P_42_n_m', 'p_4n_-2n'),
    (103, '', 'P_4_c_c', 'p_4_-2c'),
    (104, '', 'P_4_n_c', 'p_4_-2n'),
    (105, '', 'P_42_m_c', 'p_4c_-2'),
    (106, '', 'P_42_b_c', 'p_4c_-2ab'),
    (107, '', 'I_4_m_m', 'i_4_-2'),
    (108, '', 'I_4_c_m', 'i_4_-2c'),
    (109, '', 'I_41_m_d', 'i_4bw_-2'),
    (110, '', 'I_41_c_d', 'i_4bw_-2c'),
    (111, '', 'P_-4_2_m', 'p_-4_2'),
    (112, '', 'P_-4_2_c', 'p_-4_2c'),
    (113, '', 'P_-4_21_m', 'p_-4_2ab'),
    (114, '', 'P_-4_21_c', 'p_-4_2n'),
    (115, '', 'P_-4_m_2', 'p_-4_-2'),
    (116, '', 'P_-4_c_2', 'p_-4_-2c'),
    (117, '', 'P_-4_b_2', 'p_-4_-2ab'),
    (118, '', 'P_-4_n_2', 'p_-4_-2n'),
    (119, '', 'I_-4_m_2', 'i_-4_-2'),
    (120, '', 'I_-4_c_2', 'i_-4_-2c'),
    (121, '', 'I_-4_2_m', 'i_-4_2'),
    (122, '', 'I_-4_2_d', 'i_-4_2bw'),
    (123, '', 'P_4/m_m_m', '-p_4_2'),
    (124, '', 'P_4/m_c_c', '-p_4_2c'),
    (125, '1', 'P_4/n_b_m:1', 'p_4_2_-1ab'),
    (126, '1', 'P_4/n_n_c:1', 'p_4_2_-1n'),
    (127, '', 'P_4/m_b_m', '-p_4_2ab'),
    (128, '', 'P_4/m_n_c', '-p_4_2n'),
    (129, '1', 'P_4/n_m_m:1', 'p_4ab_2ab_-1ab'),
    (130, '1', 'P_4/n_c_c:1', 'p_4ab_2n_-1ab'),
    (131, '', 'P_42/m_m_c', '-p_4c_2'),
    (132, '', 'P_42/m_c_m', '-p_4c_2c'),
    (133, '1', 'P_42/n_b_c:1', 'p_4n_2c_-1n'),
    (134, '1', 'P_42/n_n_m:1', 'p_4n_2_-1n'),
    (135, '', 'P_42/m_b_c', '-p_4c_2ab'),
    (136, '', 'P_42/m_n_m', '-p_4n_2n'),
    (137, '1', 'P_42/n_m_c:1', 'p_4n_2n_-1n'),
    (138, '1', 'P_42/n_c_m:1', 'p_4n_2ab_-1n'),
    (139, '', 'I_4/m_m_m', '-i_4_2'),
    (140, '', 'I_4/m_c_m', '-i_4_2c'),
    (141, '1', 'I_41/a_m_d:1', 'i_4bw_2bw_-1bw'),
    (142, '1', 'I_41/a_c_d:1', 'i_4bw_2aw_-1bw'),
    (143, '', 'P_3', 'p_3'),
    (144, '', 'P_31', 'p_31'),
    (145, '', 'P_32', 'p_32'),
    (146, 'h', 'R_3:h', 'r_3'),
    (147, '', 'P_-3', '-p_3'),
    (148, 'h', 'R_-3:h', '-r_3'),
    (149, '', 'P_3_1_2', 'p_3_2'),
    (150, '', 'P_3_2_1', 'p_3_2"'),
    (151, '', 'P_31_1_2', 'p_31_2_(0_0_4)'),
    (152, '', 'P_31_2_1', 'p_31_2"'),
    (153, '', 'P_32_1_2', 'p_32_2_(0_0_2)'),
    (154, '', 'P_32_2_1', 'p_32_2"'),
    (155, 'h', 'R_3_2:h', 'r_3_2"'),
    (156, '', 'P_3_m_1', 'p_3_-2"'),
    (157, '', 'P_3_1_m', 'p_3_-2'),
    (158, '', 'P_3_c_1', 'p_3_-2"c'),
    (159, '', 'P_3_1_c', 'p_3_-2c'),
    (160, 'h', 'R_3_m:h', 'r_3_-2"'),
    (161, 'h', 'R_3_c:h', 'r_3_-2"c'),
    (162, '', 'P_-3_1_m', '-p_3_2'),
    (163, '', 'P_-3_1_c', '-p_3_2c'),
    (164, '', 'P_-3_m_1', '-p_3_2"'),
    (165, '', 'P_-3_c_1', '-p_3_2"c'),
    (166, 'h', 'R_-3_m:h', '-r_3_2"'),
    (167, 'h', 'R_-3_c:h', '-r_3_2"c'),
    (168, '', 'P_6', 'p_6'),
    (169, '', 'P_61', 'p_61'),
    (170, '', 'P_65', 'p_65'),
    (171, '', 'P_62', 'p_62'),
    (172, '', 'P_64', 'p_64'),
    (173, '', 'P_63', 'p_6c'),
    (174, '', 'P_-6', 'p_-6'),
    (175, '', 'P_6/m', '-p_6'),
    (176, '', 'P_63/m', '-p_6c'),
    (177, '', 'P_6_2_2', 'p_6_2'),
    (178, '', 'P_61_2_2', 'p_61_2_(0_0_5)'),
    (179, '', 'P_65_2_2', 'p_65_2_(0_0_1)'),
    (180, '', 'P_62_2_2', 'p_62_2_(0_0_4)'),
    (181, '', 'P_64_2_2', 'p_64_2_(0_0_2)'),
    (182, '', 'P_63_2_2', 'p_6c_2c'),
    (183, '', 'P_6_m_m', 'p_6_-2'),
    (184, '', 'P_6_c_c', 'p_6_-2c'),
    (185, '', 'P_63_c_m', 'p_6c_-2'),
    (186, '', 'P_63_m_c', 'p_6c_-2c'),
    (187, '', 'P_-6_m_2', 'p_-6_2'),
    (188, '', 'P_-6_c_2', 'p_-6c_2'),
    (189, '', 'P_-6_2_m', 'p_-6_-2'),
    (190, '', 'P_-6_2_c', 'p_-6c_-2c'),
    (191, '', 'P_6/m_m_m', '-p_6_2'),
    (192, '', 'P_6/m_c_c', '-p_6_2c'),
    (193, '', 'P_63/m_c_m', '-p_6c_2'),
    (194, '', 'P_63/m_m_c', '-p_6c_2c'),
    (195, '', 'P_2_3', 'p_2_2_3'),
    (196, '', 'F_2_3', 'f_2_2_3'),
    (197, '', 'I_2_3', 'i_2_2_3'),
    (198, '', 'P_21_3', 'p_2ac_2ab_3'),
    (199, '', 'I_21_3', 'i_2b_2c_3'),
    (200, '', 'P_m_-3', '-p_2_2_3'),
    (201, '1', 'P_n_-3:1', 'p_2_2_3_-1n'),
    (202, '', 'F_m_-3', '-f_2_2_3'),
    (203, '1', 'F_d_-3:1', 'f_2_2_3_-1d'),
    (204, '', 'I_m_-3', '-i_2_2_3'),
    (205, '', 'P_a_-3', '-p_2ac_2ab_3'),
    (206, '', 'I_a_-3', '-i_2b_2c_3'),
    (207, '', 'P_4_3_2', 'p_4_2_3'),
    (208, '', 'P_42_3_2', 'p_4n_2_3'),
    (209, '', 'F_4_3_2', 'f_4_2_3'),
    (210, '', 'F_41_3_2', 'f_4d_2_3'),
    (211, '', 'I_4_3_2', 'i_4_2_3'),
    (212, '', 'P_43_3_2', 'p_4acd_2ab_3'),
    (213, '', 'P_41_3_2', 'p_4bd_2ab_3'),
    (214, '', 'I_41_3_2', 'i_4bd_2c_3'),
    (215, '', 'P_-4_3_m', 'p_-4_2_3'),
    (216, '', 'F_-4_3_m', 'f_-4_2_3'),
    (217, '', 'I_-4_3_m', 'i_-4_2_3'),
    (218, '', 'P_-4_3_n', 'p_-4n_2_3'),
    (219, '', 'F_-4_3_c', 'f_-4a_2_3'),
    (220, '', 'I_-4_3_d', 'i_-4bd_2c_3'),
    (221, '', 'P_m_-3_m', '-p_4_2_3'),
    (222, '1', 'P_n_-3_n:1', 'p_4_2_3_-1n'),
    (223, '', 'P_m_-3_n', '-p_4n_2_3'),
    (224, '1', 'P_n_-3_m:1', 'p_4n_2_3_-1n'),
    (225, '', 'F_m_-3_m', '-f_4_2_3'),
    (226, '', 'F_m_-3_c', '-f_4a_2_3'),
    (227, '1', 'F_d_-3_m:1', 'f_4d_2_3_-1d'),
    (228, '1', 'F_d_-3_c:1', 'f_4d_2_3_-1ad'),
    (229, '', 'I_m_-3_m', '-i_4_2_3'),
    (230, '', 'I_a_-3_d', '-i_4bd_2c_3'),
]

LATTICE = {
    'P': ((0,0,0),),
    'A': ((0,0,0), (0, Q(1,2), Q(1,2))),
    'B': ((0,0,0), (Q(1,2), 0, Q(1,2))),
    'C': ((0,0,0), (Q(1,2), Q(1,2), 0)),
    'I': ((0,0,0), (Q(1,2), Q(1,2), Q(1,2))),
    'R': ((0,0,0), (Q(2,3), Q(1,3), Q(1,3)), (Q(1,3), Q(2,3), Q(2,3))),
    'F': ((0,0,0), (0, Q(1,2), Q(1,2)), (Q(1,2), 0, Q(1,2)), (Q(1,2), Q(1,2), 0)),
}

PRIM_BASIS = {
    'P': ((1,0,0), (0,1,0), (0,0,1)),
    'A': ((1,0,0), (0,1,0), (0, Q(1,2), Q(1,2))),
    'B': ((1,0,0), (0,1,0), (Q(1,2), 0, Q(1,2))),
    'C': ((1,0,0), (Q(1,2), Q(1,2), 0), (0,0,1)),
    'I': ((1,0,0), (0,1,0), (Q(1,2), Q(1,2), Q(1,2))),
    'R': ((Q(2,3), Q(1,3), Q(1,3)), (Q(-1,3), Q(1,3), Q(1,3)), (Q(-1,3), Q(-2,3), Q(1,3))),
    'F': ((0, Q(1,2), Q(1,2)), (Q(1,2), 0, Q(1,2)), (Q(1,2), Q(1,2), 0)),
}

TRANS = {
    'a': (Q(1,2), 0, 0), 'b': (0, Q(1,2), 0), 'c': (0, 0, Q(1,2)),
    'n': (Q(1,2), Q(1,2), Q(1,2)),
    'u': (Q(1,4), 0, 0), 'v': (0, Q(1,4), 0), 'w': (0, 0, Q(1,4)),
    'd': (Q(1,4), Q(1,4), Q(1,4)),
}

ROT_PRINC = {
    ('x', 1): ((1,0,0),(0,1,0),(0,0,1)),
    ('x', 2): ((1,0,0),(0,-1,0),(0,0,-1)),
    ('x', 3): ((1,0,0),(0,0,-1),(0,1,-1)),
    ('x', 4): ((1,0,0),(0,0,-1),(0,1,0)),
    ('x', 6): ((1,0,0),(0,1,-1),(0,1,0)),
    ('y', 1): ((1,0,0),(0,1,0),(0,0,1)),
    ('y', 2): ((-1,0,0),(0,1,0),(0,0,-1)),
    ('y', 3): ((-1,0,1),(0,1,0),(-1,0,0)),
    ('y', 4): ((0,0,1),(0,1,0),(-1,0,0)),
    ('y', 6): ((0,0,1),(0,1,0),(-1,0,1)),
    ('z', 1): ((1,0,0),(0,1,0),(0,0,1)),
    ('z', 2): ((-1,0,0),(0,-1,0),(0,0,1)),
    ('z', 3): ((0,-1,0),(1,-1,0),(0,0,1)),
    ('z', 4): ((0,-1,0),(1,0,0),(0,0,1)),
    ('z', 6): ((1,-1,0),(1,0,0),(0,0,1)),
}

ROT_DIAG = {
    ('x', "'"):  ((-1,0,0),(0,0,-1),(0,-1,0)),
    ('x', '"'):  ((-1,0,0),(0,0,1),(0,1,0)),
    ('y', "'"):  ((0,0,-1),(0,-1,0),(-1,0,0)),
    ('y', '"'):  ((0,0,1),(0,-1,0),(1,0,0)),
    ('z', "'"):  ((0,-1,0),(-1,0,0),(0,0,-1)),
    ('z', '"'):  ((0,1,0),(1,0,0),(0,0,-1)),
}

ROT_STAR = ((0,0,1),(1,0,0),(0,1,0))
I3 = ((1,0,0),(0,1,0),(0,0,1))
NEG_I3 = ((-1,0,0),(0,-1,0),(0,0,-1))

def mat_mul(A, B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)) for i in range(3))

def mat_vec(A, v):
    return tuple(sum(A[i][j]*v[j] for j in range(3)) for i in range(3))

def vec_add(u, v): return tuple(a+b for a, b in zip(u, v))
def vec_sub(u, v): return tuple(a-b for a, b in zip(u, v))
def vec_mod1(v): return tuple(x - int(x // 1) for x in v)

def mat_det(A):
    return (A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])
           -A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])
           +A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]))

def mat_inv(A):
    d = Q(mat_det(A))
    if d == 0: raise ValueError("Singular matrix")
    return (
        ((A[1][1]*A[2][2]-A[1][2]*A[2][1])/d, -(A[0][1]*A[2][2]-A[0][2]*A[2][1])/d, (A[0][1]*A[1][2]-A[0][2]*A[1][1])/d),
        (-(A[1][0]*A[2][2]-A[1][2]*A[2][0])/d, (A[0][0]*A[2][2]-A[0][2]*A[2][0])/d, -(A[0][0]*A[1][2]-A[0][2]*A[1][0])/d),
        ((A[1][0]*A[2][1]-A[1][1]*A[2][0])/d, -(A[0][0]*A[2][1]-A[0][1]*A[2][0])/d, (A[0][0]*A[1][1]-A[0][1]*A[1][0])/d),
    )

def parse_hall(hall_str):
    shift = None
    mshift = re.search(r"_\(([^)]+)\)\s*$", hall_str.strip())
    core = hall_str.strip()
    if mshift:
        nums = [Q(int(x), 12) for x in mshift.group(1).split('_')]
        if len(nums) != 3: raise ValueError("Bad origin shift")
        shift = tuple(nums)
        core = core[:mshift.start()]
    toks = core.split('_')
    lat_tok = toks[0].upper()
    centro = lat_tok.startswith('-')
    lat_sym = lat_tok.lstrip('-')
    if lat_sym not in LATTICE: raise ValueError(f"Unknown lattice {lat_tok}")
    gens = [(I3, t) for t in LATTICE[lat_sym]]
    if centro: gens.append((NEG_I3, (Q(0), Q(0), Q(0))))
    prev_axis, prev_n = None, None
    for idx, tok in enumerate(toks[1:]):
        tok = tok.lower()
        m = re.fullmatch(r"(-?)([12346])([xyz'\"*]?)([1-5abcnuvwd]*)", tok)
        if not m: raise ValueError(f"Cannot parse {tok!r} in {hall_str!r}")
        neg, nstr, ax, tstr = m.groups()
        n = int(nstr)
        if ax == '':
            if n == 1 or idx == 0: ax = 'z'
            elif idx == 1 and n == 2: ax = 'x' if prev_n in (2, 4) else "'"
            elif idx == 2 and n == 3: ax = '*'
            else: raise ValueError(f"Ambiguous axis in {hall_str}")
        if ax in ('x', 'y', 'z'):
            R = ROT_PRINC[(ax, n)]
            if n != 1: prev_axis, prev_n = ax, n
            axis_dir = ax
        elif ax in ("'", '"'):
            R = ROT_DIAG[(prev_axis if prev_axis else 'z', ax)]
            axis_dir = None
        else:
            R = ROT_STAR
            axis_dir = None
        if neg == '-': R = tuple(tuple(-x for x in row) for row in R)
        t = (Q(0), Q(0), Q(0))
        for ch in tstr:
            if ch in TRANS: t = vec_add(t, TRANS[ch])
            else:
                tv = [Q(0), Q(0), Q(0)]
                tv['xyz'.index(axis_dir)] = Q(int(ch), n)
                t = vec_add(t, tuple(tv))
        gens.append((R, vec_mod1(t)))
    if shift is not None:
        gens = [(R, vec_mod1(vec_add(t, vec_sub(mat_vec(R, shift), shift)))) for R, t in gens]
    return lat_sym, gens

def close_group(gens, max_n=256):
    G = [(I3, (Q(0), Q(0), Q(0)))]
    seen = set(G)
    i = 0
    while i < len(G):
        R1, t1 = G[i]; i += 1
        for R2, t2 in gens:
            R = mat_mul(R1, R2)
            t = vec_mod1(vec_add(mat_vec(R1, t2), t1))
            if (R, t) not in seen:
                seen.add((R, t)); G.append((R, t))
                if len(G) > max_n: raise RuntimeError("Group closure exceeded bound")
    return G

def to_primitive(lat_sym, G):
    Bcols = PRIM_BASIS[lat_sym]
    B = tuple(tuple(Q(Bcols[j][i]) for j in range(3)) for i in range(3))
    Binv = mat_inv(B)
    Qm = {}
    for R, t in G:
        Rp_q = mat_mul(Binv, mat_mul(R, B))
        if not all(x.denominator == 1 for row in Rp_q for x in row):
            raise ValueError(f"Non-integral primitive matrix in {lat_sym}")
        Rp = tuple(tuple(int(x) for x in row) for row in Rp_q)
        tp = vec_mod1(mat_vec(Binv, t))
        if Rp in Qm:
            if Qm[Rp] != tp: raise ValueError("Centering inconsistency")
        else:
            Qm[Rp] = tp
    return Qm

def expected_pg(n):
    ranges = [
        (1,1,'C1',1),(2,2,'Ci',2),(3,5,'C2',2),(6,9,'Cs',2),(10,15,'C2h',4),
        (16,24,'D2',4),(25,46,'C2v',4),(47,74,'D2h',8),(75,80,'C4',4),(81,82,'S4',4),
        (83,88,'C4h',8),(89,98,'D4',8),(99,110,'C4v',8),(111,122,'D2d',8),(123,142,'D4h',16),
        (143,146,'C3',3),(147,148,'S6',6),(149,155,'D3',6),(156,161,'C3v',6),(162,167,'D3d',12),
        (168,173,'C6',6),(174,174,'C3h',6),(175,176,'C6h',12),(177,182,'D6',12),(183,186,'C6v',12),
        (187,190,'D3h',12),(191,194,'D6h',24),(195,199,'T',12),(200,206,'Th',24),(207,214,'O',24),
        (215,220,'Td',24),(221,230,'Oh',48)
    ]
    for a, b, nm, o in ranges:
        if a <= n <= b: return nm, o
    raise ValueError(n)

def build_all_230():
    out = {}
    for n, code, hm, hall in ITVB_230:
        lat_sym, gens = parse_hall(hall)
        G = close_group(gens)
        Qm = to_primitive(lat_sym, G)
        pg_name, pg_ord = expected_pg(n)
        if len(Qm) != pg_ord or len(G) != pg_ord * len(LATTICE[lat_sym]):
            raise ValueError(f"Order mismatch in SG {n}")
        for A, tA in Qm.items():
            for B, tB in Qm.items():
                c = vec_sub(vec_add(mat_vec(A, tB), tA), Qm[mat_mul(A, B)])
                if not all(x.denominator == 1 for x in c):
                    raise ValueError(f"Non-integral cocycle in SG {n}")
        elems = [{"A": [list(r) for r in A], "t": [[x.numerator, x.denominator] for x in Qm[A]]} for A in sorted(Qm)]
        out[str(n)] = {"no": n, "code": code, "hm": hm, "hall": hall, "lat": lat_sym, "pg": pg_name, "pg_order": pg_ord, "elems": elems}
    return out

if __name__ == "__main__":
    data = build_all_230()
    print(f"Verified {len(data)}/230 space groups in primitive basis.")
