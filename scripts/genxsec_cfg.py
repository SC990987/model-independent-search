# GenXSecAnalyzer over MiniAOD, reading only run/lumi products (fast: no event data is needed).
import FWCore.ParameterSet.Config as cms
import os
process = cms.Process("XSEC")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.MessageLogger.cerr.FwkReport.reportEvery = 100000
process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(-1))
process.source = cms.Source("PoolSource",
    fileNames=cms.untracked.vstring(*os.environ["XSEC_FILES"].split(",")),
    processingMode=cms.untracked.string("RunsAndLumis"),
    skipBadFiles=cms.untracked.bool(True),
    duplicateCheckMode=cms.untracked.string("noDuplicateCheck"))
process.xsec = cms.EDAnalyzer("GenXSecAnalyzer")
process.p = cms.Path(process.xsec)
