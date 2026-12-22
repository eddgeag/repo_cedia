#!/bin/bash

nohup Rscript pipeline_lab.R $1  > salida.out 2>&1 &
