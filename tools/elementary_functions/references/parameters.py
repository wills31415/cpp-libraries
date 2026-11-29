"""Paramètres des tables que les points de référence visent aussi (bords de sous-intervalles et
de morceaux) : partagés par generate.py (tables) et les familles de références."""

EXP_BITS = 7                      # 2^7 = 128 sous-intervalles
EXP_N = 1 << EXP_BITS

LOG_BITS = 9                      # c = j / 512
LOG_FIRST, LOG_LAST = 362, 724    # z dans [√2/2, √2)  ⇒  j = round(512 z) dans [362, 724]

LGAMMA_FIRST, LGAMMA_LAST = 4, 80   # morceaux centrés en c = k/8 : [0,4375 ; 10,0625)

ERF_SMALL = 0.25                  # |x| < 1/4 : série ; au-delà, erfc(x) = e^{-x²} F(x)
ERFC_SPLIT = 4.0                  # morceaux de largeur 1/8 sous 4, 1/2 au-delà
ERFC_END = 28.0                   # erfc(x) < 2^-1100 au-delà : 0


def erfc_pieces():
    """Centres et demi-largeurs des morceaux de F, dans l'ordre de la table."""
    pieces = []
    x = ERF_SMALL
    while x < ERFC_SPLIT:
        pieces.append((x + 1 / 16, 1 / 16))
        x += 1 / 8
    while x < ERFC_END:
        pieces.append((x + 1 / 4, 1 / 4))
        x += 1 / 2
    return pieces
