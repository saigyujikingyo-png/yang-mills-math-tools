# 第 66 轮　矩形周长、短圆信息与有限裸参数质量下端

**进度。** 基本 \(SU(2)\) 的普通原格在同一裸参数的所有空间边长 \(L\ge4\) 上，\(\beta\le.826\) 时 \(a\Delta_L>.0647\)，\(\beta\le.8238\) 时 \(a\Delta_L>.1865\)。[同一张整数表及两次扩盒](math_tools/handoffs/2026-12-12/variance66/README.md)保留 Gauss 投影和所有中心扇区。裸参数随细化无界的轨迹仍缺统一物理下端。

## 1　大裸参数下的原格

以下取固定正维紧连通矩阵群和忠实酉表示，四维各向同性 Wilson 作用，普通周期。时距若无另述均以格步计。最短的阅读次序如下。

* [端点表示 (49)](math_tools/handoffs/2026-12-12/spatial-maxwell66/SECTORS.md) 在同一原场比较固定端点的多条空间路，费用是每根边的总命中率先平方再求和。解析核展开到指定矩阶，只对该阶保留有限类端点表示。跨越真时间键时不逐步重新作全 Gauss 平均。
* [矩形 (52)](math_tools/handoffs/2026-12-12/spatial-maxwell66/PERIMETER.md) 沿三个轴逐步展开路径，再将两端的转弯位置随机化。若 \(1\le v\le u\)，两旁向周期至少 \(\lceil\sqrt v\rceil\)，矩形不绕回，则 \(\|I-\rho(W_{u,v})\|_{2p}\le C\sqrt{pu/\beta}\)。[闭环 (57)](math_tools/handoffs/2026-12-12/spatial-maxwell66/LOOPS.md) 对 \(\rho\) 的非平凡不可约分量得
\[
       e^{-C(u/\beta+uv/\beta^2)}
                  \le w_\pi(u,v)\le e^{-c(u+v)/\beta}.
\]
  延长长边用同一周期正转移的对数凸性。这个负对数的上端不给正弦张力。
* [开盒和时间绕圈](math_tools/handoffs/2026-12-12/spatial-maxwell66/CYLINDER.md)、[对径两片 (22)](math_tools/handoffs/2026-12-12/spatial-maxwell66/INFORMATION.md)、[任意时间片 (28)](math_tools/handoffs/2026-12-12/spatial-maxwell66/FAR.md) 给出实际时间信息的 Maxwell 首项。令 \(d=\dim G,\ h=\log(2+\beta),\ \epsilon_\beta=h^{5/4}\beta^{-1/4}\)。空间边长至少 \(\lfloor(\beta/h)^{1/4}\rfloor\)，体积 \(V=L^3\)。若偶数 \(N\to\infty\) 且 \(N^4\epsilon_\beta\to0\)，则全片对径互信息和 \(2\log Z(N)-\log Z(2N)\) 乘 \(N^3/V\) 都趋于 \(d\pi^2/24\)。在每个有限空间先取时间真空，对相同增长区间内的间隔 \(w\)，两片互信息乘 \(w^3/V\) 趋于 \(d\pi^2/720\)。
* [变量变换](math_tools/handoffs/2026-12-12/spatial-maxwell66/TRANSPORT.md)、[分层估计](math_tools/handoffs/2026-12-12/spatial-maxwell66/SHELLS.md)、[热迹](math_tools/handoffs/2026-12-12/spatial-maxwell66/HEAT.md)、[周长在小场上的应用](math_tools/handoffs/2026-12-12/spatial-maxwell66/REFINED.md)、[保留三次顶点上的一阶差 (62)](math_tools/handoffs/2026-12-12/spatial-maxwell66/SHARP.md) 一起给出长圆上端。令 \(m_0\) 为不超过 \(c_G\sqrt\beta\) 的最大二幂。三条空间边长均至少 \(2m_0\) 时
\[
    \frac{2\log Z(t)-\log Z(2t)}{V}
          \le C_G\log(2+\beta)\min(t,m_0)^{-3},\qquad t\ge4.
\]
  这只在格步计的短距离提供有效衰减。在指定对数裸参数轨迹上 \(a m_0\to0\)，固定物理体积里格点数的增长仍超过这个密度上端的下降。

## 2　前缀、后验及动力学

[同片试场](math_tools/handoffs/2026-12-12/spatial-maxwell66/TRIAL.md)、[树坐标](math_tools/handoffs/2026-12-12/spatial-maxwell66/TREE.md)、[全表 (10)](math_tools/handoffs/2026-12-12/spatial-maxwell66/MEAN.md) 针对指定的平稳根上端估计器。给每一弦选取自己的正自伴次核，弦内重复使用。若全表总费用有界，\(\beta\to\infty\)、\(\log\beta=o(\log L)\)，两侧时间弧均至少两格，则每弦平均循环数除以 \(\log L\) 的下极限严格大于 \(2.0386\)。两侧都趋向无限格步时常数升至 \(2.0522\)。约束针对固定次核，不能用它反推真实纯度低。

[微盒及带内信息](math_tools/handoffs/2026-12-12/innovations66/README.md) 分开处理细链接报告和直粗边报告。盒中轨道的可读性不能直接作为整带能分辨两条空弧次序的证明。[物理低窗与整色热浴](math_tools/handoffs/2026-12-12/bulk-six66/README.md) 给出另一项待验证的充分条件。在已指定的带差源上，若偶奇整片更新的人工时间 \(T/a^2\) 自相关有共同率 \(u>0\)，则对应支撑相的正谱底至少 \(\sqrt{2u}\)。实际人工时间率仍未知。

## 3　核验

本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py
~~~

发行包的根入口同时冷跑四个目录，参见包根说明。整数、浮点、条件命题以及先后极限分别列在 [AUDIT](math_tools/handoffs/2026-12-12/spatial-maxwell66/AUDIT.md)。[来源与 PR](math_tools/handoffs/2026-12-12/spatial-maxwell66/SOURCES.md) 记录本轮检索及可迁移范围。
