from flask import Flask, render_template, jsonify, request
import random
import sympy as sp
from sympy import sin, cos, exp, log, sqrt, tan, atan, asin

import threading
import os

BASE_DIR = os.path.dirname(os.path.abspath(__file__))

app = Flask(__name__, static_folder=os.path.join(BASE_DIR, "img"))
app.config['JSON_AS_ASCII'] = False

x = sp.Symbol("x")
functions =[(x, x**2/2), (x**2, x**3/3), (sin(x), -cos(x)), (cos(x), sin(x)), (exp(x), exp(x)),
            (log(x), x*log(x) - x), (sin(x)**2/cos(x)**2 + 1, tan(x)), (x*exp(x), (x - 1)*exp(x)),
            (exp(2*x), exp(2*x)/2), (sin(2*x), -cos(2*x)/2), (cos(2*x), sin(2*x)/2), (x*sin(x), -x*cos(x) + sin(x)),
            (x*cos(x), x*sin(x) + cos(x)), (sin(x)/cos(x), -log(cos(x))), (sin(x)**2/cos(x)**2, -x + tan(x)),
            (1/(x + 1), log(x + 1)), (1/(x**2 + 1), atan(x)), (1/sqrt(x), 2*sqrt(x)), (1/sqrt(x), 2*sqrt(x)),
            (exp(x)*sin(x), (sin(x) - cos(x))*exp(x)/2), (exp(x)*cos(x), (sin(x) + cos(x))*exp(x)/2),
            (sin(x)**2/2 - cos(x)**2/2, x/2 - sin(2*x)/4), (-sin(x)**2/2 + cos(x)**2/2 + 1/2, x/2 + sin(2*x)/4),
            (-x**2/(2*sqrt(1 - x**2)) + sqrt(1 - x**2)/2 + 1/(2*sqrt(1 - x**2)), x*sqrt(1 - x**2)/2 + asin(x)/2),
            (1/sqrt(1 - x**2), asin(x)), (exp(x)*sin(2*x), (sin(2*x) - 2*cos(2*x))*exp(x)/5), (exp(x)*cos(2*x), (2*sin(2*x) + cos(2*x))*exp(x)/5),
            (log(x)/x, log(x)**2/2), (log(x)**2/x, log(x)**3/3), (-4*x**2/(2*x**2 + 2)**2 + 1/(2*x**2 + 2) + 1/(2*(x**2 + 1)), x/(2*(x**2 + 1)) + atan(x)/2),
            (exp(x)*sin(x), (sin(x) - cos(x))*exp(x)/2), (exp(x)*cos(x), (sin(x) + cos(x))*exp(x)/2), (exp(x)*sin(2*x), (sin(2*x) - 2*cos(2*x))*exp(x)/5),
            (exp(x)*cos(2*x), (2*sin(2*x) + cos(2*x))*exp(x)/5),(sin(x)**3, cos(x)**3/3 - cos(x)),
            (x**2*sin(x), -x**2*cos(x) + 2*x*sin(x) + 2*cos(x)), (x**2*cos(x), x**2*sin(x) + 2*x*cos(x) - 2*sin(x)),
            (cos(x)**3, -sin(x)**3/3 + sin(x)), (log(x**2), x*log(x**2) - 2*x), (x**3*exp(x), (x**3 - 3*x**2 + 6*x - 6)*exp(x)),
            (x*exp(x**2), exp(x**2)/2), (sin(x)*cos(x), sin(x)**2/2), (cos(x)*sin(x), sin(x)**2/2), ((x + 1)/(3*x - 1)**3, (-3*x - 1)/(81*x**2 - 54*x + 9)),
            (exp(x) + 1/x, exp(x) + log(x))]
# 微分の問題
def make_prob_diff():
    x = sp.Symbol('x')

    qa_all_dict = {}
    F = [0,]
    function_types = ['polynomial', 'exponential', 'logarithmic', 'trigonometric']

    for i in range(1,10):

        if i < 4:


            chosen_function = random.choice(function_types)

            if chosen_function == 'polynomial':
                # 2次多項式の例: ax^2 + bx + c
                a = random.randint(0, 10)
                b = random.randint(0, 10)
                c = random.randint(0, 10)
                f = a*x**2 + b*x + c
                if f == 0:
                    f = 1/x

            elif chosen_function == 'exponential':
                # 指数関数の例: a^x, e^x
                base = [*range(2,5), sp.E]
                a = random.choice(base)
                f = a**x
            elif chosen_function == 'trigonometric' or chosen_function == 'logarithmic' :
                # 三角関数の例: sin(x)、cos(x)、tan(x)
                funcs = [sp.sin, sp.cos, sp.tan, sp.log]
                func = random.choice(funcs)
                f = func(x)

            F.append(f)
        elif i < 7:
            j, k = random.choices(range(1,4),k=2)
            f0 = F[j]
            g0 = F[k]
            f = (f0)*(g0)

        else:
            j, k = random.choices(range(1,4),k=2)
            f0 = F[j]
            g0 = F[k]
            f = f0.subs(x, g0)


        df = sp.diff(f,x)

        f = sp.latex(f)
        df = sp.latex(df)

        qa_all_dict[i] = {"question": f, "answer": df}

    return qa_all_dict

# ロピタルの定理
def make_prob_lhopital():
    x = sp.Symbol('x')

    candidates = [
        ((sp.exp(x) - 1 - x)/x**2, 0),
        ((x - sp.sin(x))/x**3, 0),
        (sp.log(x)/x, sp.oo),
        (x/sp.exp(x), sp.oo),
        ((1 - sp.cos(x))/x**2, 0),
        ((sp.tan(x) - x)/x**3, 0),
        ((sp.exp(2*x) - 1)/sp.sin(3*x), 0),
        ((sp.exp(x) - sp.exp(-x))/sp.sin(x), 0),
        ((sp.log(1 + x) - x)/x**2, 0),
        (x**2/sp.exp(x), sp.oo),
        ((sp.sqrt(x) - 1)/(x - 1), 1),
        ((sp.cos(x) - 1)/(sp.exp(x**2) - 1), 0),
    ]

    qa_all_dict = {}
    for i in range(1, 7):
        f, a = random.choice(candidates)
        lim = sp.limit(f, x, a)
        qa_all_dict[i] = {
            "question": sp.latex(f),
            "point": sp.latex(a),
            "answer": sp.latex(lim)
        }

    return qa_all_dict


# 無限級数の収束判定
def make_prob_series():
    n = sp.Symbol('n', positive=True, integer=True)

    qa_all_dict = {}
    for i in range(1, 7):
        kind = random.choice(['p', 'geometric', 'factorial', 'npr', 'alternating'])

        if kind == 'p':
            p = random.choice([sp.Rational(1, 2), 1, sp.Rational(3, 2), 2, 3])
            term = 1/n**p
            conv = sp.Sum(term, (n, 1, sp.oo)).is_convergent()
            answer = "収束" if conv else "発散"
            hint = "p級数: 指数 p が 1 より大きいかどうかを確認する。"
        elif kind == 'geometric':
            r = random.choice([sp.Rational(3, 10), sp.Rational(1, 2), sp.Rational(4, 5),
                                sp.Rational(-1, 2), sp.Rational(6, 5), sp.Rational(-6, 5), sp.Rational(3, 2)])
            term = r**n
            conv = sp.Sum(term, (n, 1, sp.oo)).is_convergent()
            answer = "収束" if conv else "発散"
            hint = "等比級数: 公比の絶対値が1未満かどうかを確認する。"
        elif kind == 'factorial':
            p = random.choice([1, 2, 3])
            term = n**p/sp.factorial(n)
            conv = sp.Sum(term, (n, 1, sp.oo)).is_convergent()
            answer = "収束" if conv else "発散"
            hint = "比判定法: 階乗の増加は多項式の増加より速い。"
        elif kind == 'npr':
            p = random.choice([1, 2])
            r = random.choice([sp.Rational(1, 2), sp.Rational(4, 5), sp.Rational(3, 2), sp.Rational(6, 5)])
            term = n**p * r**n
            conv = sp.Sum(term, (n, 1, sp.oo)).is_convergent()
            answer = "収束" if conv else "発散"
            hint = "比判定法: 多項式因子は公比の効果を変えない。"
        else:
            p = random.choice([sp.Rational(1, 2), 1, 2])
            term = (-1)**n / n**p
            conv = sp.Sum(term, (n, 1, sp.oo)).is_convergent()
            absconv = sp.Sum(1/n**p, (n, 1, sp.oo)).is_convergent()
            if absconv:
                answer = "絶対収束"
            elif conv:
                answer = "条件収束"
            else:
                answer = "発散"
            hint = "交代級数判定法と、絶対値を取った級数の収束を両方確認する。"

        qa_all_dict[i] = {
            "question": sp.latex(term),
            "answer": answer,
            "hint": hint
        }

    return qa_all_dict


# 勾配と方向微分
def make_prob_gradient():
    x = sp.Symbol('x')
    y = sp.Symbol('y')

    pool = [x**2*y, x*y**2, sp.sin(x)*y, x*sp.cos(y), sp.exp(x)*y,
            x**2 + y**2, x**3 - 3*x*y**2, sp.log(x**2 + y**2 + 1)]
    angles = [sp.pi/6, sp.pi/4, sp.pi/3, sp.pi/2, sp.Rational(2, 3)*sp.pi, sp.Rational(5, 6)*sp.pi]

    qa_all_dict = {}
    for i in range(1, 7):
        f = random.choice(pool)
        theta = random.choice(angles)
        a = random.randint(-2, 2)
        b = random.randint(-2, 2)

        fx = sp.diff(f, x)
        fy = sp.diff(f, y)
        ux, uy = sp.cos(theta), sp.sin(theta)

        grad_x = fx.subs({x: a, y: b})
        grad_y = fy.subs({x: a, y: b})
        duf = sp.simplify(fx*ux + fy*uy).subs({x: a, y: b})
        duf = sp.simplify(duf)

        qa_all_dict[i] = {
            "question": sp.latex(f),
            "point": f"({a}, {b})",
            "theta": sp.latex(theta),
            "grad": rf"\left({sp.latex(grad_x)},\ {sp.latex(grad_y)}\right)",
            "answer": sp.latex(duf)
        }

    return qa_all_dict


# ラグランジュの未定乗数法
def make_prob_lagrange():
    x = sp.Symbol('x')
    y = sp.Symbol('y')
    lam = sp.Symbol('lambda')

    families = [
        (x*y, x + y,
         "この制約直線上では $f=xy$ は上に凸な放物線になるため、この点で最大になります（最小値は存在しません）。"),
        (x**2 + y**2, x + y,
         "この制約直線上では $f=x^2+y^2$ は下に凸な放物線になるため、この点で最小になります（最大値は存在しません）。"),
        (x + 2*y, x**2 + y**2,
         "制約が円という有界な閉曲線なので、2つの停留点のうち $f$ の値が大きい方が最大値、小さい方が最小値です。"),
        (x**2*y, x + y,
         "この制約直線上では $f$ は有界でないため、この停留点は最大・最小ではなく局所的な停留点にとどまります。"),
    ]

    qa_all_dict = {}
    for i in range(1, 5):
        f, g, note = random.choice(families)
        c = random.randint(1, 6)

        fx, fy = sp.diff(f, x), sp.diff(f, y)
        gx, gy = sp.diff(g, x), sp.diff(g, y)

        sols = sp.solve([sp.Eq(fx, lam*gx), sp.Eq(fy, lam*gy), sp.Eq(g, c)], [x, y, lam], dict=True)

        results = []
        for sdict in sols:
            if x in sdict and y in sdict and lam in sdict:
                xv, yv, lv = sdict[x], sdict[y], sdict[lam]
                if xv.is_real and yv.is_real:
                    fval = sp.simplify(f.subs({x: xv, y: yv}))
                    results.append({
                        "point": rf"\left({sp.latex(xv)},\ {sp.latex(yv)}\right)",
                        "lam": sp.latex(lv),
                        "value": sp.latex(fval)
                    })

        qa_all_dict[i] = {
            "question": sp.latex(f),
            "constraint": rf"{sp.latex(g)} = {c}",
            "fx": sp.latex(fx),
            "fy": sp.latex(fy),
            "gx": sp.latex(gx),
            "gy": sp.latex(gy),
            "system": rf"{sp.latex(fx)} = \lambda\left({sp.latex(gx)}\right),\quad "
                      rf"{sp.latex(fy)} = \lambda\left({sp.latex(gy)}\right),\quad {sp.latex(g)} = {c}",
            "results": results if results else None,
            "note": note if results else "この範囲では実数解が見つかりませんでした。"
        }

    return qa_all_dict


# 陰関数微分
def make_prob_implicit():
    x = sp.Symbol('x')
    y = sp.Symbol('y')

    pool = [
        x**2 + y**2 - 4,
        x**2*y + y**3 - x,
        sp.sin(x*y) - x,
        sp.exp(x*y) - x - y,
        x**3 + y**3 - 3*x*y,
        x**2 - y**2 - 1,
        x*y**2 + y - x**2,
    ]

    qa_all_dict = {}
    for i in range(1, 7):
        F = random.choice(pool)
        Fx = sp.diff(F, x)
        Fy = sp.diff(F, y)
        dydx = sp.simplify(-Fx/Fy)

        qa_all_dict[i] = {
            "question": sp.latex(F),
            "answer": sp.latex(dydx)
        }

    return qa_all_dict


# 連鎖律（多変数）
def make_prob_chain_rule():
    x = sp.Symbol('x')
    y = sp.Symbol('y')
    t = sp.Symbol('t')
    s = sp.Symbol('s')

    f_pool = [x**2*y, x*sp.sin(y), sp.exp(x)*y, x**2 + y**2, x*y**2]
    single_var = [(t**2, sp.sin(t)), (sp.cos(t), t**2), (sp.exp(t), t), (t, t**3)]
    two_var = [(s*t, s + t), (s**2 - t**2, 2*s*t), (s + t, s - t)]

    qa_all_dict = {}
    for i in range(1, 6):
        f = random.choice(f_pool)
        mode = random.choice(["single", "two"])
        fx_sym = sp.diff(f, x)
        fy_sym = sp.diff(f, y)

        if mode == "single":
            xt, yt = random.choice(single_var)
            dxdt = sp.diff(xt, t)
            dydt = sp.diff(yt, t)
            raw = fx_sym*dxdt + fy_sym*dydt
            substituted = raw.subs({x: xt, y: yt}, simultaneous=True)
            final = sp.simplify(substituted)

            qa_all_dict[i] = {
                "mode": "single",
                "question": rf"z={sp.latex(f)},\ x={sp.latex(xt)},\ y={sp.latex(yt)}",
                "fx": sp.latex(fx_sym),
                "fy": sp.latex(fy_sym),
                "dxdt": sp.latex(dxdt),
                "dydt": sp.latex(dydt),
                "raw": sp.latex(raw),
                "substituted": sp.latex(substituted),
                "answer": rf"\frac{{dz}}{{dt}} = {sp.latex(final)}"
            }
        else:
            xs, ys = random.choice(two_var)
            dxds = sp.diff(xs, s)
            dxdt = sp.diff(xs, t)
            dyds = sp.diff(ys, s)
            dydt = sp.diff(ys, t)
            raw_s = fx_sym*dxds + fy_sym*dyds
            raw_t = fx_sym*dxdt + fy_sym*dydt
            sub_s = raw_s.subs({x: xs, y: ys}, simultaneous=True)
            sub_t = raw_t.subs({x: xs, y: ys}, simultaneous=True)
            final_s = sp.simplify(sub_s)
            final_t = sp.simplify(sub_t)

            qa_all_dict[i] = {
                "mode": "two",
                "question": rf"z={sp.latex(f)},\ x={sp.latex(xs)},\ y={sp.latex(ys)}",
                "fx": sp.latex(fx_sym),
                "fy": sp.latex(fy_sym),
                "dxds": sp.latex(dxds),
                "dyds": sp.latex(dyds),
                "dxdt": sp.latex(dxdt),
                "dydt": sp.latex(dydt),
                "raw_s": sp.latex(raw_s),
                "raw_t": sp.latex(raw_t),
                "substituted_s": sp.latex(sub_s),
                "substituted_t": sp.latex(sub_t),
                "answer": rf"\partial_s z = {sp.latex(final_s)},\ \partial_t z = {sp.latex(final_t)}"
            }

    return qa_all_dict


# 広義積分
def make_prob_improper_integral():
    x = sp.Symbol('x')

    candidates = [
        (1/x**2, 1, sp.oo),
        (1/x, 1, sp.oo),
        (sp.exp(-x), 0, sp.oo),
        (1/sp.sqrt(x), 0, 1),
        (1/x, 0, 1),
        (1/(1 + x**2), -sp.oo, sp.oo),
        (1/x**2, 0, 1),
        (sp.exp(-x**2), -sp.oo, sp.oo),
        (1/sp.sqrt(1 - x**2), -1, 1),
        (1/x**sp.Rational(3, 2), 1, sp.oo),
        (x*sp.exp(-x**2), 0, sp.oo),
    ]

    qa_all_dict = {}
    for i in range(1, 7):
        f, a, b = random.choice(candidates)
        val = sp.integrate(f, (x, a, b))
        divergent = val in (sp.oo, -sp.oo, sp.zoo) or val.has(sp.oo)

        qa_all_dict[i] = {
            "question": sp.latex(f),
            "lower": sp.latex(a),
            "upper": sp.latex(b),
            "answer": "発散" if divergent else sp.latex(val)
        }

    return qa_all_dict


# 偏微分の問題
def make_prob_partial():
    x = sp.Symbol('x')
    y = sp.Symbol('y')

    qa_all_dict = {}
    F = [x, y, x*y]

    for i in range(1,10):
        function_types = ['polynomial', 'exponential', 'logarithmic', 'trigonometric']
        chosen_function = random.choice(function_types)
        X = random.choice([x,y, x*y, x+y])
        if chosen_function == 'polynomial':
            # 2次多項式の例: ax^2 + bx + c

            a = random.randint(0, 4)
            b = random.randint(0, 4)
            c = random.randint(0, 4)
            f = a*X**2 + b*X + c
            if f == 0:
                f = 1/X

        elif chosen_function == 'exponential':
                # 指数関数の例: a^x, e^x
            base = [*range(2,5), sp.E]
            a = random.choice(base)
            f = a**X
        elif chosen_function == 'trigonometric' or chosen_function == 'logarithmic' :
            # 三角関数の例: sin(x)、cos(x)、tan(x)
            funcs = [sp.sin, sp.cos, sp.tan, sp.log]
            func = random.choice(funcs)
            f = func(X)

        F.append(f)

    for i in range(1,10):
        a,b  = random.sample(F,k=2)
        f = a*b
        dfx = sp.diff(f,x)
        dfy = sp.diff(f,y)

        f = sp.latex(f)
        dfx = sp.latex(dfx)
        dfy = sp.latex(dfy)

        qa_all_dict[i] = {"question": f, "answer_x": dfx, "answer_y": dfy}

    return qa_all_dict


# 積分
def make_prob_integrate():
    x = sp.Symbol('x')
    t = sp.Symbol('t')


    qa_all_dict = {}

    qa = random.choices(functions, k=10)

    for i in range(1,7):
        q,a = qa[i]
        q = sp.latex(q)
        a = sp.latex(a)
        qa_all_dict[i] = {"question": q, "answer": a}

    return qa_all_dict


def make_prob_taylor():
    x = sp.Symbol('x')

    qa_all_dict = {}

    function_types = ['polynomial', 'exponential', 'logarithmic', 'trigonometric']

    for i in range(1,4):
        chosen_function = random.choice(function_types)

        if chosen_function == 'polynomial':

            funcs = [(1/x, 1), (sp.sqrt(x), 1), (1/(x-1), 0), (sp.sqrt(x+1), 0)]

            f, A = random.choice(funcs)

        elif chosen_function == 'exponential':
            # 指数関数の例: a^x, e^x
            base = [*range(2,5), sp.E]
            a = random.choice(base)
            f = a**x
            A = 0
        elif chosen_function == 'trigonometric' or chosen_function == 'logarithmic' :
            # 三角関数の例: sin(x)、cos(x)、tan(x)
            funcs = [sp.sin, sp.cos, sp.tan, sp.log]
            a = random.randint(1,3)
            func = random.choice(funcs)
            f = func(a*x)
            if func == sp.log:
                A = 1
            else:
                A = 0


        deg = random.randint(2,4)
        ans = sp.series(f, x, A, deg)


        f = sp.latex(f)
        ans = sp.latex(ans.removeO())
        qa_all_dict[i] = {
            "question": f,
            "center": sp.latex(A),
            "degree": deg,
            "answer": ans + rf" + O\left((x - {sp.latex(A)})^{{{deg}}}\right)"
        }

    return qa_all_dict


def make_prob_extremum():
    x = sp.Symbol('x')

    qa_all_dict = {}

    for i in range(1, 4):
        # 初等関数の選択
        functions = [sp.exp(-x**2), x/(x**2+1), 1/(x**2+1)]
        # func = random.choice(elementary_functions)

        # 係数と変数の定義
        a = random.randint(-1, 1)
        b = random.randint(-5, 5)
        c = random.randint(-5, 5)
        d = random.randint(-5, 5)
        f = a*x**3 + b*x**2 + c*x + d

        g = random.choice(functions)
        f = random.choice([g, g, g, g, f])

        # 極値問題の解を求める
        f_prime = sp.diff(f, x)
        critical_points = sp.solveset(f_prime, x, domain=sp.S.Reals)

        # 2階導関数を用いて極値の種類を判定
        f_double_prime = sp.diff(f_prime, x)
        extremum_points = {}
        for point in critical_points:
            point_value = f_double_prime.subs(x, point)
            if point_value > 0:
                extremum_points[point] = "極小値"
            elif point_value < 0:
                extremum_points[point] = "極大値"
            else:
                extremum_points[point] = "判定不能"

        # 問題と解答を辞書に格納
        question = sp.latex(f)
        if extremum_points:
            answer = '、'.join([rf"\(x={sp.latex(point)}\): {value}" for point, value in extremum_points.items()])
        else:
            answer = "極値を取る点はありません。"

        qa_all_dict[i] = {"question": question, "answer": answer}


    return qa_all_dict

def make_prob_matrix_op():

    qa_all_dict = {}


    # 行列の次元と要素をランダムに生成
    dimensions = [(2, 2), (2, 3), (3, 2), (3, 3)]
    operations = ['足し算', '引き算', '掛け算']

    for j in range(1, 7):
        dimension = random.choices(dimensions, k=2)
        operation = random.choice(operations)

        matrix_A = sp.Matrix([[random.randint(-5, 5) for _ in range(dimension[0][1])] for _ in range(dimension[0][0])])

        if j <= 3:
            matrix_B = sp.Matrix([[random.randint(-5, 5) for _ in range(dimension[0][1])] for _ in range(dimension[0][0])])
        else:
            matrix_B = sp.Matrix([[random.randint(-5, 5) for _ in range(dimension[1][1])] for _ in range(dimension[1][0])])

        if operation == '足し算':
            try:
                result = matrix_A + matrix_B
            except ValueError:
                result = "計算できません"
        elif operation == '引き算':
            try:
                result = matrix_A - matrix_B
            except ValueError:
                result = "計算できません"
        else:
            try:
                result = matrix_A * matrix_B
            except ValueError:
                result ="計算できません"

        answer = f"{sp.latex(result)}"

        qa_all_dict[j] = {
            "operation": operation,
            "matrix_a": sp.latex(matrix_A),
            "matrix_b": sp.latex(matrix_B),
            "answer": answer
        }


    return qa_all_dict

# 2変数関数きょくち
def make_prob_extremum2():
    x = sp.Symbol('x')
    y = sp.Symbol('y')

    qa_all_dict = {}

    for i in range(1, 4):

        # 係数と変数の定義
        f = 0
        for xi in range(3):
            for yi in range(3):
                if xi + yi > 2: break
                c = random.randint(-2, 2)
                f += c * x**xi * y**yi

        # 極値問題の解を求める
        fx = sp.diff(f, x)
        fy = sp.diff(f, y)
        critical_points = sp.solve([fx, fy], [x, y], dict=True)

        fxx = sp.diff(fx, x)
        fxy = sp.diff(fx, y)
        fyy = sp.diff(fy, y)



        # 2階導関数を用いて極値の種類を判定
        answers = []
        for point in critical_points:
            point_xy = (point[x], point[y])
            fxx_v = sp.simplify(fxx.subs(point))
            fxy_v = sp.simplify(fxy.subs(point))
            fyy_v = sp.simplify(fyy.subs(point))
            D = sp.simplify(fxx_v * fyy_v - fxy_v * fxy_v)
            f_value = sp.simplify(f.subs(point))

            if D > 0:
                if fxx_v > 0:
                    verdict = rf"極小値 \( {sp.latex(f_value)} \)"
                elif fxx_v < 0:
                    verdict = rf"極大値 \( {sp.latex(f_value)} \)"
                else:
                    verdict = "判定不能"
            elif D < 0:
                verdict = "鞍点"
            else:
                verdict = "判定不能"

            answers.append(rf"\((x,y)=({sp.latex(point_xy[0])}, {sp.latex(point_xy[1])})\): {verdict}")

        # 問題と解答を辞書に格納
        question = sp.latex(f)
        if answers:
            answer = ', '.join(answers)
        else:
            answer = "停留点が存在しないため、極値はありません。"

        qa_all_dict[i] = {"question": question, "answer": answer}


    return qa_all_dict

def make_prob_matrix_rank():
    x = sp.Symbol('x')

    qa_all_dict = {}
    dimensions = [(2, 3), (3, 2), (3, 3), (4,3),(3,4), (4,4)]

    for j in range(1, 7):
        dimension = random.choice(dimensions)

        matrix_A = sp.Matrix([[random.randint(-4, 4) for _ in range(dimension[1])] for _ in range(dimension[0])])

        rank_A = matrix_A.rank()
        result = rank_A
        operation = "rank"
        matrix_AA = matrix_A.echelon_form()


        qa_all_dict[j] = {
            "matrix_a": sp.latex(matrix_A),
            "rank": sp.latex(result),
            "echelon": sp.latex(matrix_AA)
        }


    return qa_all_dict

def make_prob_matrix_inverse():
    qa_all_dict = {}
    dimensions = [(2, 2)]*3 +[(3, 3)]*2+ [(4, 4)]

    for j in range(1, 7):
        dimension = dimensions[j-1]

        matrix_A = sp.Matrix([[random.randint(-3, 4) for _ in range(dimension[1])] for _ in range(dimension[0])])
        detA = matrix_A.det()
        if detA == 0:  # 確実に逆行列が存在する行列を選ぶ
            answer = None
        else:
            inverse_A = matrix_A.inv()
            answer = sp.latex(inverse_A)

        qa_all_dict[j] = {
            "matrix_a": sp.latex(matrix_A),
            "determinant": sp.latex(detA),
            "inverse": answer
        }

    return qa_all_dict


# 極限
def make_prob_limits():
    x = sp.Symbol('x')

    qa_all_dict = {}

    # (式, 収束点, 表示用の収束点ラベル) のプール
    # 0/0 の不定形、三角関数の極限、無限遠での極限、片側極限などを混ぜる
    candidates = [
        ((x**2 - 1)/(x - 1), 1),
        ((x**2 - 4)/(x - 2), 2),
        ((x**2 - 9)/(x + 3), -3),
        ((x**3 - 1)/(x - 1), 1),
        (sp.sin(x)/x, 0),
        ((1 - sp.cos(x))/x**2, 0),
        (sp.sin(2*x)/x, 0),
        (sp.sin(3*x)/sp.sin(x), 0),
        (sp.tan(x)/x, 0),
        ((sp.exp(x) - 1)/x, 0),
        (sp.log(1 + x)/x, 0),
        (1/x, sp.oo),
        ((2*x + 1)/(x - 3), sp.oo),
        ((3*x**2 + 1)/(x**2 - 5), sp.oo),
        ((x**2 + 1)/x, sp.oo),
        (sp.sqrt(x**2 + 1) - x, sp.oo),
        (1/x**2, 0),
        ((x - 1)/sp.Abs(x - 1), sp.Symbol('1^+')),
    ]

    for i in range(1, 8):
        f, a = random.choice(candidates)

        if isinstance(a, sp.Symbol):
            # 片側極限 (x -> 1+)
            point = 1
            lim = sp.limit(f, x, point, dir='+')
            question = sp.latex(f)
            arrow = r"x \to 1^{+}"
        else:
            point = a
            lim = sp.limit(f, x, point)
            question = sp.latex(f)
            arrow = rf"x \to {sp.latex(a)}"

        qa_all_dict[i] = {
            "question": question,
            "arrow": arrow,
            "answer": sp.latex(lim)
        }

    return qa_all_dict


# index.htmlに記載する内容
@app.route("/")
def result():
    return render_template('index.html')


@app.route("/differential")
def diff():
    my_dic = make_prob_diff()
    return render_template('diff.html', message=my_dic)

@app.route("/partial")
def partial():
    my_dic = make_prob_partial()
    return render_template('partial.html', message=my_dic)

@app.route("/limits")
def limits():
    my_dic = make_prob_limits()
    return render_template('limits.html', message=my_dic)

@app.route("/limits_visual")
def limits_visual():
    return render_template('limits_visual.html')

@app.route("/partial_visual")
def partial_visual():
    return render_template('partial_visual.html')

@app.route("/lhopital")
def lhopital():
    my_dic = make_prob_lhopital()
    return render_template('lhopital.html', message=my_dic)

@app.route("/series")
def series():
    my_dic = make_prob_series()
    return render_template('series.html', message=my_dic)

@app.route("/gradient")
def gradient():
    my_dic = make_prob_gradient()
    return render_template('gradient.html', message=my_dic)

@app.route("/lagrange")
def lagrange():
    my_dic = make_prob_lagrange()
    return render_template('lagrange.html', message=my_dic)

@app.route("/implicit")
def implicit():
    my_dic = make_prob_implicit()
    return render_template('implicit.html', message=my_dic)

@app.route("/chain_rule")
def chain_rule():
    my_dic = make_prob_chain_rule()
    return render_template('chain_rule.html', message=my_dic)

@app.route("/improper_integral")
def improper_integral():
    my_dic = make_prob_improper_integral()
    return render_template('improper_integral.html', message=my_dic)

@app.route("/series_visual")
def series_visual():
    return render_template('series_visual.html')

@app.route("/gradient_visual")
def gradient_visual():
    return render_template('gradient_visual.html')

@app.route("/lagrange_visual")
def lagrange_visual():
    return render_template('lagrange_visual.html')

@app.route("/improper_integral_visual")
def improper_integral_visual():
    return render_template('improper_integral_visual.html')

@app.route("/integrate")
def integrate():
    my_dic = make_prob_integrate()
    return render_template('integrate.html', message=my_dic)

@app.route("/taylor")
def taylor():
    my_dic = make_prob_taylor()
    return render_template('taylor.html', message=my_dic)

@app.route("/extremum")
def extremum():
    my_dic = make_prob_extremum()
    return render_template('extremum.html', message=my_dic)

@app.route("/extremum2")
def extremum2():
    my_dic = make_prob_extremum2()
    return render_template('extremum2.html', message=my_dic)

@app.route("/visual_calculus")
def visual_calculus():
    return render_template('visual_calculus.html')

@app.route("/matrix_op")
def matrix_op():
    my_dic = make_prob_matrix_op()
    return render_template('matrix_op.html', message=my_dic)

@app.route("/matrix_rank")
def matrix_rank():
    my_dic = make_prob_matrix_rank()
    return render_template('matrix_rank.html', message=my_dic)

@app.route("/matrix_inverse")
def matrix_inverse():
    my_dic = make_prob_matrix_inverse()
    return render_template('matrix_inverse.html', message=my_dic)

@app.route("/vsss")
def index():
    # “ペア” は同じ share1/share2 を２セット用意しておく
    cards = []
    for design in ["one","two","three","four","five","joker"]:
        for i in range(2):
            cards.append({
                "design": design,
                "share": f"shares/{design}/share{i+1}.svg",
            })
    random.shuffle(cards)

    # 2人へ配布
    hand1 = cards[:6]
    hand2 = cards[6:]
    # 上で作った hand1, hand2 を渡す

    print(hand1,hand2)
    return render_template("vsss.html", hand1=hand1, hand2=hand2)

# スコア保存用ファイルパス
SCORE_FILE = os.path.join(BASE_DIR, 'best_score.txt')
# ファイルアクセスの排他制御用ロック
file_lock = threading.Lock()

def read_score():
    """ファイルからベストスコアを読み込む。ファイルがなければ None を返す。"""
    if not os.path.exists(SCORE_FILE):
        return None
    with file_lock, open(SCORE_FILE, 'r') as f:
        try:
            return int(f.read().strip())
        except ValueError:
            return None

def write_score(score: int):
    """ファイルにベストスコアを書き込む（上書き）。"""
    with file_lock, open(SCORE_FILE, 'w') as f:
        f.write(str(score))

@app.route('/api/best_score', methods=['GET'])
def get_best_score():
    best = read_score()
    return jsonify({'bestScore': best})

@app.route('/api/best_score', methods=['POST'])
def post_best_score():
    data = request.get_json()
    score = data.get('score')
    if score is None:
        return jsonify({'error': 'score not provided'}), 400

    best = read_score()
    # 新記録なら更新
    if best is None or score < best:
        write_score(score)
        best = score

    return jsonify({'bestScore': best})


if __name__ == '__main__':
    app.run(host="0.0.0.0", port=8000, debug=True)
