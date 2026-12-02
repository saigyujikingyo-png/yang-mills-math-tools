# 静止谱区间可以在两个端点独立选中心

固定同一静止正谱 \(C(s)=\int e^{-sm}d\nu(m)>0\)。其缓冲、时间差阶数、空间投影和相均已固定。用户给出的 \(Q_\delta=C(s-\delta)C(s+\delta)-C(s)^2\) 是正双副本 Laplace 配对，成对乘子为 \(\cosh[\delta(m_1-m_2)]-1\)。还可直接用它的无穷小极限
\[
 V(s)=C(s)C''(s)-C'(s)^2=\tfrac12\iint(m_1-m_2)^2e^{-s(m_1+m_2)}d\nu_1 d\nu_2 .
\]
只在分析中用导数。给 Wilson 的两个目标只含有限个正时距读数。\(V\) 非负且对数凸，单一质量时恒为零。\(V/C^2=\operatorname{Var}_s(m)\)，\(V\le Q_\delta/\delta^2\)。[原静止应力读者与归一](uv_rest_anchor.md) · [已发布的共同 Casimir 中心编译器](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/db072da23f5a6f6f85854d0715cef3648ddac25f)

令 \(w=(u+v)/2\)。将中点弦法用于 \(V\) 和 \(F=C^2/s^2\)，有
\[
 \sup_{u\le s\le v}s^2\operatorname{Var}_s(m)\le
 \frac{w^4}{C(w)^4}\max_{(x,y)=(u,v),(v,u)}
                    \frac{C(y)^2 V(x)}{y^2}.
\]
因为 \(\log F\) 的弦减函数值是两端为零的凹函数，最大值至多其中心值的两倍。\(\log V\) 直接取端点上弦。关键在于这一步内插的是同一个 \(V\)。在每个端点 \(x\) 再任意选择 \(0<\delta_x<x\)、\(p_x>0\)，由 \(2(\cosh z-1)\ge z^2\) 得
\[
 V(x)\le C(x)H_x,\quad
 H_x=\frac{p_x C(x-\delta_x)+p_x^{-1}C(x+\delta_x)-2C(x)}{\delta_x^2}.
\]
证明取 \(\lambda_x=-\log(p_x)/\delta_x\)，先用任意中心的平方损失上控方差，再逐质量上控平方损失。两端的中心和宽度都可独立选择。固定端点及差分宽度，将 \(p_x\) 优化得到
\[
 \inf_p C(x)H_x=
 \frac{2C(x)}{\sqrt{C(x-\delta_x)C(x+\delta_x)}+C(x)}
 \frac{Q_{\delta_x}(x)}{\delta_x^2}.
\]
前因子至多为一。因此在相同的端点读数和弦覆盖下，这个端点上端至少与直接的无中心双副本一样紧。

## 两条有理线性行

取 \(K=\gamma y^2/w^4\)，\(\gamma>0\)。给每个端点各选正有理 \(a,b\)。若在原配对上证明
\[
 2aC(y)+bC(x)+\frac{H_x}{K a^2 b}\ \le\ 4C(w),
\]
四项的算几平均（前项分成两份）就给 \(C(y)^2 C(x)H_x\le K C(w)^4\)，从而该端点通过。最后一项的系数是 \(1/(K a^2b)\)。当四因子严格为正时，优化这两个尺规给回原乘积条件；零因子以极限处理。

给出同一事件上有理的 \(L_s\le C(s)\le U_s\)。取 \(a=L_w/U_y\)、\(b=L_w/U_x\)、\(h=K L_w^4/(U_y^2 U_x)\)、\(T=2L_x+\delta_x^2 h\)。只要
\[
                 T^2\ge4U_{x-\delta_x}U_{x+\delta_x},
\]
就能直接取 \(p_x=T/(2U_{x-\delta_x})\) 令 \(H_x\le h\)，两条线性行全用有理数，临界等号同样适用。此选择来自二次式 \(U_-p^2-Tp+U_+\) 的顶点。同一时刻的系数合并后取上下端，可以利用额外抵消。没有可用的正中心下端时仍可先指定尺规，直接向 Wilson 环方程证明线性行。联合工作区间与确定性环证书应各按其覆盖解释。[独立端点工具与复算](rest_variance_endpoints.py)
