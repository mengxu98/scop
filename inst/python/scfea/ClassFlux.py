# -*- coding: utf-8 -*-
"""

@author: wnchang
"""

import torch
import torch.nn as nn


class FLUX(nn.Module):
    def __init__(self, matrix, n_modules, f_in = 50, f_out = 1):
        super(FLUX, self).__init__()
        self.inSize = f_in

        self.m_encoder = nn.ModuleList([
                                        nn.Sequential(nn.Linear(self.inSize,8, bias = False),
                                                      nn.Tanhshrink(),
                                                      nn.Linear(8, f_out),
                                                      nn.Tanhshrink()
                                                      )
                                        for i in range(n_modules)])


    def updateC(self, m, n_comps, cmMat):

        c = torch.zeros((m.shape[0], n_comps), dtype=m.dtype, device=m.device)
        for i in range(c.shape[1]):
            tmp = m * cmMat[i,:]
            c[:,i] = torch.sum(tmp, dim=1)

        return c


    def forward(self, x, n_modules, n_genes, n_comps, cmMat):

        m = torch.cat([
            self.m_encoder[i](x[:, i * n_genes:(i + 1) * n_genes])
            for i in range(n_modules)
        ], dim=1)
        c = self.updateC(m, n_comps, cmMat)

        return m, c
