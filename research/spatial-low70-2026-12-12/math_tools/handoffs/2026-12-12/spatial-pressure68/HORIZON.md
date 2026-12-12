# 长时间的格点上端

设 \(G,\rho,F,S,S_2,V\) 同 [BULK](BULK.md)，\(h=\log(2+\beta)\)。这里允许 \(m\) 取到小固定倍数的 \(\sqrt\beta\)，不作小比值极限。

## 1　有限格估计

取 \(\beta^{1/4}\le m\le c_0\sqrt\beta\) 的二幂，\(c_0>0\) 只依模型且充分小。四条偶周期在 \([m,2m]\) 时
\[
                  F=N f_\beta+H_\beta+O_G(1).                      \tag{H1}
\]
当其中一条周期取 \(m\) 作时间，
\[
       S(m)=H_\beta+O_G(1),\qquad S_2(m)=H_\beta+O_G(1).            \tag{H2}
\]
这两式是[第 67 轮 (M1)–(M2)](../current-audit67/BUDGET.md)替换高模余项的结果。具体地，[TRIAL (10)](TRIAL.md) 使 \(N\log(2m)/\beta^2\) 换成 \(N/\beta^2\)，而 [MASS](../current-audit67/MASS.md) 的系数误差 \(N/(m^2\beta)\) 仍有界。行列式中 \(C N f_b/m\) 用一小份 \(\beta N f_b^2\) 加 \(C N/(m^2\beta)\) 支付，另一项 \(C N f_b^2\log(2m)\) 再取一小份。固定图的覆盖和读数界原已容许这个 \(m\)。在 (H2) 下端须用原两片密度与[联合小球](../current-audit67/BUDGET.md)，只作三张圆的差不能恢复它。

三条空间周期均至少 \(2m\)，最长为 \(X\)，可以为奇数。先以最长轴作传递方向应用 (H1)–(H2)，再按[同格扩轴](../current-audit67/BUDGET.md)处理另外两轴，得任意 \(t\ge m\)
\[
  0\le S(t)/V\le S_2(t)/V\le
                   C_G\left(m^{-3}+\frac h{X m^2}\right).           \tag{H3}
\]
在最大允许二幂处，\(X\ge\sqrt\beta h\) 即可使右端 \(O_G(\beta^{-3/2})\)。若在时长 \(N_t\) 的实际时间圆上，任两片的两条弧长均至少为 \(m\)，则其互信息至多 \(2S(m)\)，由[正转移支配 (30)](../spatial-maxwell66/FAR.md)成立。取时间圆趋于无穷也给同盒时间真空的相同上端。

四条周期至少 \(2m\) 且最长为 \(X\)，用同样的次序和凸割线有
\[
              \left|\frac{F}{N}-f_\beta\right|
                  \le C_G\left(m^{-4}+\frac{h}{X m^3}\right).      \tag{H4}
\]
故同一裸参数下每格热力学压力误差为 \(O_G(\beta^{-2})\)。这里没有让三维总热迹随格距一致，按物理体积换算时 (H3) 仍乘 \(a_{\rm lat}^{-3}\)。

## 2　阈值的反向检查

当所有空间周期均为偶数且在 \([m,2m]\)，按 (H1)–(H2) 有
\(\log\operatorname{Tr}T^m,\log\operatorname{Tr}T^{2m}=H_\beta+O_G(1)\)，\(T\) 已经除以实际首值。记 \(z_i=(\lambda_i/\lambda_0)^m\)，\(D_j=\sum_i z_i^j\)。在 \(z_i<D_2/(2D_1)\) 的部分，平方和小于等于 \(D_2/2\)。故至少 \(c_G e^{H_\beta}\) 个本征值计重满足 \(z_i\ge c_G\)。即使取 \(m\asymp c_0\sqrt\beta\)，也不会在这个比例的普通短盒上得到接近一的纯度。这个检验只涉及固定比例的四维辅助盒。长空间轴的 (H3) 已分开处理该截距。
