from fractions import Fraction as Q


def nm(x):
    a=Q(str(x))*1000000
    assert abs(a-round(a))<Q(1,100000),(x,a)
    return round(a)
def mn(x):return ''if x is None else float(x/1000000)
def qstr(x):return ''if x is None else str(x)
