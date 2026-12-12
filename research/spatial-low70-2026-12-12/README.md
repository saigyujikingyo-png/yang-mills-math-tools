# 第 70 轮　真实首值、热迹和无限体积压力

普通四维周期 Wilson 作用，群 \(G\) 为固定紧连通矩阵群，固定忠实酉表示，\(d=\dim G>0\)。每边概率 Haar，每个几何面一次，作用为 \(1-\operatorname{ReTr}\rho(U_p)/\dim\rho\) 乘 \(\beta\)。本文使用全 Gauss 投影，保留全部中心扇区。长度按格步计。

## 结果

令 \(V=L_1L_2L_3\)，\(\ell(L)\) 为同一空间下原转移首值的对数，\(F=\log Z^{\rm raw}\) 按实际长度，\(S(t)=F(t;L)-t\ell(L)\)。取 \(1\ll m=O(\sqrt\beta)\)，另外各周期无上限。每格压力多项式 \(f_\beta^*\) 定义见 [第 69 轮 (14)](math_tools/handoffs/2026-12-12/spatial-third69/THIRD.md)。同一常数 \(C_G\) 和形状函数 \(\Phi,\Psi\) 见 [形状式](math_tools/handoffs/2026-12-12/spatial-third69/ANALYTIC.md)。令 \(H_\beta=(d/2+\dim Z(\mathfrak g))\log\beta+u_G\log\log\beta\)，其中 \(u_G\) 是 \(\mathfrak{su}(2)\) 简单理想的个数。

* [真空与每格压力](math_tools/handoffs/2026-12-12/spatial-low70/BULK.md)给出对所有 \(L_i\ge m\) 一致的
\[
 \frac{\ell(L)}V
 = f_\beta^*+\frac d{\pi^2}\sum_{n\in\mathbb Z^3\setminus0}
               \left(\sum_i n_i^2 L_i^2\right)^{-2}+o(m^{-4}).
\]
无限体积压力因而为 \(f_\beta^*+o(\beta^{-2})\)。对 \(t\ge m\)，\(S(t)=H_\beta+C_G+\Psi(t;L)+o(tV/m^4)\)。
* 若 \(\min L_i/t\to\infty,\ 1\ll t=O(\sqrt\beta)\)，则
\(S(t)=H_\beta+\frac{d\pi^2}{45}V/t^3+o(V/t^3)\)。碰撞熵的体积系数为 \(d\pi^2/24\)，同一截距仍在。无需最长边的对数条件。[固定能窗](math_tools/handoffs/2026-12-12/spatial-low70/ACTION.md)和[增长能窗 (26)](math_tools/handoffs/2026-12-12/spatial-low70/BULK.md)都用真空归一。
* [作用涨落](math_tools/handoffs/2026-12-12/spatial-low70/ACTION.md)给真配分下的总作用中心极限定律和两项单面展开。[首修正 (31)](math_tools/handoffs/2026-12-12/spatial-low70/COEFFICIENT.md)适用于一般表示，基本 \(SU(n)\) 与公开的两个圈积分逐项吻合。
* [单片电荷和链接切分](math_tools/handoffs/2026-12-12/variance69/README.md)有独立的全时长估计。最大本征值的负对数首项为 \((d/2)b(S)\log\beta\)，\(b(S)\) 是两组边的森林秩之和减总森林秩。余项 \(O_G(V+V\log\beta/\min L_i)\) 对薄切面可能占主导。另有同缝的 Casimir 与电表局部极限。

## 如何排除稀有高本征值

1. [实际代表与换元](math_tools/handoffs/2026-12-12/bulk-ten70/README.md)由轴向段积构造。有限低频先条件化，[完整规范导数](math_tools/handoffs/2026-12-12/pressure-ghost70/README.md)仍保留全顶点空间。
2. [低腿](math_tools/handoffs/2026-12-12/spatial-low70/LOW.md)、[高频](math_tools/handoffs/2026-12-12/spatial-low70/TAIL.md)、[条件积分](math_tools/handoffs/2026-12-12/spatial-low70/INTEGRAL.md)在固定形状处理真实似然的尾。对路径读数用极限律取 Hölder，[同片三个共同根绕圈](math_tools/handoffs/2026-12-12/spatial-low70/READ.md)的误差只按长宽比的幂增长。
3. [同圆小球](math_tools/handoffs/2026-12-12/spatial-low70/VACUUM.md)用两片联合密度给范数上端，再由长圆割线给另一端。每条轴的真空斜率先在所有横向周期上一致控制，随后在原配分中逐轴延长，保持同一截距。单看固定形状配分会遗漏稀有本征值，[有限谱反例](math_tools/handoffs/2026-12-12/spatial-low70/check.py)保留这种错误。

## 核查与界限

从项目根运行以下命令，需 Python 3 和 NumPy，不联网，不生成新链。下载版另有 replay-all.py，依次检查四份新稿。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-low70/check.py
~~~

测试包含 675 例条件变换、四轴行列式、独立形状和、54 例逐轴斜率夹逼、圆群与基本 \(SU(2)\) 的 Wick 检验。有限复算检验公式和反向例，完整推导是数学文稿，未经整体形式化。[来源及对照](math_tools/handoffs/2026-12-12/spatial-low70/SOURCES.md)列明各次系数的比较范围。

对数裸轨迹上 \(a\sqrt\beta\to0\)。[长圆上端 (27)](math_tools/handoffs/2026-12-12/spatial-low70/BULK.md)仍随原格体积增长，未得指定物理厚度、无界物理体积和稠密源族的共同动力学下界。
