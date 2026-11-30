# A malha do transiente da chuva refinada por um indicador de erro (Zienkiewicz-Zhu em p_w e p_a, marcacao de Dorfler),
# no talude da Serie B de Rahardjo et al. (2007): o FS e a diferenca entre os modelos (i) e (iii) contra a malha. Usa as
# classes do SlopeRandomFieldRefinement (as mesmas do Rahardjo2007), compiladas aqui de la
set(SRF ${CMAKE_CURRENT_SOURCE_DIR}/../SlopeRandomFieldRefinement)
add_pz_target(NAME ChuvaAdaptativa
              SOURCES main.cpp ${SRF}/UnsatModel.cpp ${SRF}/UnsatModel.h ${SRF}/UnsatAnalysis.cpp ${SRF}/UnsatAnalysis.h
                      ${SRF}/HPMaterial.h ${SRF}/LayerGMesh.cpp ${SRF}/LayerGMesh.h ${SRF}/PointLocator.h
                      ${SRF}/RainTransient.cpp ${SRF}/RainTransient.h
              REQUIRED PZ_BUILD_PLASTICITY_MATERIALS)
target_include_directories(ChuvaAdaptativa PRIVATE ${SRF})
