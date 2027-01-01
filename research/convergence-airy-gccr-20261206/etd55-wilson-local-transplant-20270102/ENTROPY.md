# EN · 只用立方盒配分，取出含全部重数的热熵

**PROVED-DRAFT。** EN1–3 是独立的有限格推导，使用 [ETD53 CB1–2](../etd53-wilson-local-rank-20270102/CUBE.md) 的正传递、压力界和超立方对称性。EN4 增加压力极限假设。所用熵为首根归一传递在 Gibbs 权下的 Shannon 熵，等于整个有限盒热态的 von Neumann 熵。不是空间纠缠熵。它与上一轮 $2F(j)-F(2j)$ 的二阶 Rényi 熵不同。

## EN1 · 四条边一起动，为什么能测一个方向

固定同一格距、同一裸耦合和四维普通各向同性 Wilson 作用。令 $p_\infty$ 为该格距下每格 log 配分的无限极限。令
$$
 A(l)=\log Z(l)-p_\infty\prod_i l_i ,\qquad
 K_j=A(j,j,j,j).
$$
对立方截面 $j^3$ 的一条轴，把传递矩阵除以最大根，能量为 $E_i=-\log(\lambda_i/\lambda_0)$，只计正根，按重数编号。$E_0=0$。写
$$
 F(s)=\log\sum_i e^{-s E_i},\quad
 S_j=F(j)-jF'(j)=-\sum_i \mu_i\log\mu_i,\quad
 \mu_i=e^{-jE_i-F(j)} .
$$
固定另外三条边时，$A(s,\cdot)=cs+F(s)$，c 与 s 无关。因而
$K_j-j\partial_1 A(j^4)=S_j$。
四条轴在立方点的导数一致。这里每次只延拓一个时间变量，不需要将四条边同时延拓为实数。问题是整数格上的实际对角差是否真的近似上述四份导数之和。

## EN2 · 由各轴二阶界得到混合差分

取 $j\ge8,\ r=\lfloor j/2\rfloor,\ M=8^4 K_r,\ B=4M^2+8M+8$。各整数边在 $[j,3j]$ 时，$0\le A\le M$。将其中一边延拓为 $s\in[j,3j]$，CB 给 $F(s/2)\le M$，因为 $s/2\ge r$ 而其他边不小于 r。故在 s 的热权下
$$
 \Pr(sE\ge y)\le\min(1,e^{M-y/2}),\quad
 0\le s^2 F''(s)\le\mathbb E(sE)^2\le B .
$$
最后一个估计分段积分 $2y\Pr(sE\ge y)$，分点为 $2M$。此外 Jensen 给 $\mathbb E(sE)\le2M$。这些微分合法，半时迹有限即可控制所有固定阶矩。因此 $|j\partial_1 A(j^4)|\le4M$，每一轴的同向二阶前差由 $B(h/j)^2$ 控制，另三边固定在整数，无需混合导数存在。

记前差 $\Delta_h^x$，取不同方向 x、y，$1\le h\le j$ 为整数，基点所有坐标在 $[j,2j]$。令 $d=\lfloor\log_2(j/h)\rfloor$。利用
$\Delta_{2h}^x/2-\Delta_h^x=(\Delta_h^x)^2/2$，
两项望远镜展开给
$$
 \big|\Delta_h^x\Delta_h^y A-\tfrac14\Delta_{2h}^x\Delta_{2h}^y A\big|
 \le \tfrac32 B(h/j)^2 .
$$
只在 $2h\le j$ 时作此扩张，故所有位置都在已控区间。迭代 d 次，末项用 $4M$，且 $4^{-d}\le4(h/j)^2$，得到
$$
 |\Delta_h^x\Delta_h^y A|\le (16M+\tfrac32 Bd)(h/j)^2. \tag{EN2}
$$
这一行是同时改变四边的关键。仅凭各轴一阶 Lipschitz 不能在除以 h 后忽略混合项。

## EN3 · 可直接使用的有限误差区间

令 $v=h/j,\ q=1+v$，定义
$$
 C(j,j+h)=q^4\log Z(j^4)-\log Z((j+h)^4).
$$
$q^4$ 的系数保证无限压力项恰消去。四边按顺序作前差，与全在原基点作前差相比，共付 $0+1+2+3=6$ 个 EN2。四个同轴 Taylor 余项共付 $2Bv^2$。因 $0\le q^4-1-4v\le11v^2$，代入 EN1 得
$$
 \boxed{\left|\frac{C(j,j+h)}{q^4-1}-S_j\right|
 \le \frac{v}{4}\big[140M+(2+9d)B\big].} \tag{EN3}
$$
这里可取 $K_r\le C(r,2r)$，故误差预算本身也只需立方盒，不必知道 $p_\infty$。若有经认证的配分区间，按四盒有符号组合取端点，区间宽度还需除以 $q^4-1$。取 $h=1$ 有小离散误差，却会放大采样噪声。宜在可分辨的 h 上同时计算区间。常数刻意宽松，未宣称已有足够窄的物理数值。

**重数阈值。** 若除选定真空外另有 $jE_1\le y$，则
$$
 S_j\ge H_2(y)=\log(1+e^{-y})+\frac{y}{1+e^y}.
$$
只留头两个权，随后按降序加回更小的权使熵不减。证明为增加权 z 时，导数符号由 $\sum_i w_i \log(w_i/z)\ge0$ 决定。再用 $H_2$ 递减。若至少 m 个权不低于 $x=e^{-y}$，同一导数在单一坐标变化时最多从正变负，最小值在端点。故可改用
$$
 \min_{1\le k\le m}
 \left[\log(k+(m-k)x)-\frac{(m-k)x\log x}{k+(m-k)x}\right].
$$
当上端严格小于相应阈值才能排除。$S_j<\log 2$ 带严格余量可排除一个相对该尺度趋零的额外能级，不能直接排除大盒极限中的无质量行为。

## EN4 · 收敛的对象与极限次序

取 $n=1/a_N$，$Q_N(R)$ 如 [UV3](LIMIT.md)。只假设在正物理边的紧集上 $Q_N\to Q$ 局部一致，Q 连续。可为全列，亦可指定同一子列。则 $M$ 在每一紧集上一致有界。对 $j=\lfloor nR\rfloor,\ h=\lfloor\delta j\rfloor$，固定 $0<\delta<1$ 先令 N 趋于无穷，EN3 左边的配分商局部一致趋向
$$
 T_\delta(R)=
 \frac{R^4(1+\delta)^4}{(1+\delta)^4-1}
 [Q(R)-Q((1+\delta)R)] .
$$
由 EN3，$S_j$ 与该商的渐近差在紧集上一致为 $O(\delta(1+|\log\delta|))$。因而 $T_\delta$ 一致 Cauchy，$\delta\downarrow0$ 给连续 S，且真正的 $S_{\lfloor nR\rfloor}$ 也局部一致趋于 S。于是 Q 右导数处处等于 $-4S(R)/R^5$。连续右导数即连续导数，例如用一致差商在紧区间等分后求和。再用 $Q(\infty)=0$ 得
$$
 S(R)=-\frac{R^5}{4}Q'(R),\qquad
 Q(R)=4\int_R^\infty S(v)\,\frac{dv}{v^5}. \tag{EN4}
$$
这一步没有交换导数与未知的截止极限。只用 $C_j=O(1)$ 且缺少 U3 时，可沿 UV3 抽取子列后采用 EN4。EN3 仍逐格有效。

[entropy.py](entropy.py) 核验混合差分放大、有限对角读数和重数端点，并设带常数衰减模、无质量尺度与重复真空的对照。

## EN5 · 可复用的有理区间检查器

[certify.py](certify.py) 除 EN3 外还有一个无需小步长的上界。令 $t=\lfloor j/2\rfloor$，同一立方截面 $j^3$ 上的时间割线给
$$
 S_j\le\frac{F(t)-(t/j)F(j)}{1-t/j}
   =\frac{t j^3}{1-t/j}[p(t,j^3)-p(j^4)]
   \le\frac{t}{j-t}C(t,j).
$$
最后一式只把较短盒的三条空间边同时缩到 t。程序取两个上端的较小者。若严格小于
$\log(3/2)+\log(2)/3=H_2(\log 2)$ 的有理下界，就有 $(\lambda_1/\lambda_0)^j<1/2$，即 $E_1>\log(2)/j$。用正项展开 $\log x=2\operatorname{atanh}((x-1)/(x+1))$ 的前 48 项。输出给出保守有理下界，单位为格单位。

运行 `python3 -I -B certify.py input.json`。所需边长为 $t,2t,j,j+h$，重合者只给一次。下面是**合成的双真空拒绝对照**，不是规范场数据。

```json
{
  "quantity": "logZ",
  "common_action_id": "synthetic-double-vacuum",
  "joint_enclosure": true,
  "j": 16,
  "h": 1,
  "logZ": {
    "8":  ["0.69314718","0.69314719"],
    "16": ["0.69314718","0.69314719"],
    "17": ["0.69314718","0.69314719"]
  }
}
```

所有值都是未除以体积的自然对数，区间端点填十进制字符串、整数字面量或分数字符串。实际使用需同时覆盖同一 Wilson 作用、同一裸参数与所有体积，以可追踪的作用 ID 替换示例。相同的每点真空平移会严格相消。程序不能核验 ID 的物理真实性或输入覆盖概率，不能把独立误差条变成同时覆盖证明。未过阈值是**无判定**。即使单次通过也不是连续或无限体积证书。
