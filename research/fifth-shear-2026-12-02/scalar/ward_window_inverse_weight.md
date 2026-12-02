# 聚合 Wilson 行究竟能测到多少深红外逆矩

采用资料侧的同源静止剪切、同一物理缓冲及几何时距 \(s_{J+i}=s_J\gamma^i\)，固定 \(a=1/128,c=1/7,\gamma=889/768,p=5,d=\gamma^{-5}\)。令 \(y=s_J E,\ F_J=\int g_a(e^{-y})d\mu\)。将原合并行的精确无界极限记为 \(U_\infty\)。对同一相、同一源满足 Ward 五阶逆矩条件的谱，有定量必要条件
\[
 -U_\infty\ \ge\ F_J+
 41.29478\int_{0<s_JE\le1}(s_J E)^{-5}\,d\mu .
\]
因此若原作用只给带误差的渐近下界 \(U_\infty\ge-\varepsilon\)，它也直接给这段物理低能五阶逆矩的上界 \((\varepsilon-F_J)/41.29478\)。固定原场投影下端或有限正权可以沿反方向否证一个拟议预算。系数来自单一固定模板的九个尺度，未做最优化。[固定原稿的合并行与极限顺序](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a2e7fb4cee22ad780850d996e1de689bab309f56/research/math_tools/handoffs/2026-12-02/wilson-window-scale/README.md)

写 \(S(z)=g_c(z)-d g_a(z)\)，\(H(t)=g_a(e^{-\gamma t})-g_c(e^{-t})\ge0\)。令原有限精确行 \(U_K=\sum_{i=0}^{K-1}d^{-i-1}\int S(e^{-\gamma^iy})d\mu\)。逐层求和给恒等式
\[
 d^{-K}F_{J+K}-U_K=F_J+\sum_{i=0}^{K-1}d^{-i-1}\int H(\gamma^iy)\,d\mu.
\]
若 \(0<y\le1\)，取首个 \(n\ge0\) 使 \(\gamma^ny\ge1\)。对 \(i=n+j,\ j=0,\dots,8\)，有 \(\gamma^iy\in[\gamma^j,\gamma^{j+1}]\)。记 \(f(t)=t^5H(t)\)。在两窗都打开时，\((1-a)H=e^{-\gamma t}-1+\gamma(1-e^{-t})\) 递增。仅外侧项打开时，\((1-a)f=t^5(e^{-\gamma t}-a)\)，其导数的符号为 \(5-\gamma t-5a e^{\gamma t}\)，只会从正变负。两个关窗以后 \(f=0\)。故每一区间的最小值在端点，且
\[
 \sum_{i=n}^{n+8}d^{-i-1}H(\gamma^iy)
 \ge { \gamma^5\over y^5}\sum_{j=0}^8
       \min\{f(\gamma^j),f(\gamma^{j+1})\}
 > {41.29478\over y^5}.
\]
有理核验用正指数的 Taylor 级数给两处指数取相反方向的端点。有限阶段 \(K\ge9\) 的同一估计已覆盖 \(\gamma^{-(K-9)}\le y\le1\)。取极限时，Ward 可和性给 \(d^{-K}F_{J+K}\to0\)；Bernstein 合并行与精确行之差按发布的 \(O(m^{-1/2})\) 消失。九阶系数以上述几何时距为前提，整数下取整的时距需要重新比较端点。[系数有理核验](ward_window_inverse_weight.py)

这是对原 Wilson 应证行的灵敏度估计。计算其真实值仍需先在固定 \(m,K,J\) 做体积、格距与指定真空的同源匹配，然后才取精度极限。固定格盒上的工作带权和紧窗终点使用不同的量词。[同盒剪切结果](shear_doublet_tent.md)
