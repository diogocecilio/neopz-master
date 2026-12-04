# O modelo completo das Eqs. 7.5 e 7.6 do formulacao/balanco_massa (os termos do gradiente da massa especifica, o chi
# de Bishop e o tipo de grao) no talude do Rahardjo et al. (2007), solo f50 a 18 mm/h, modelo (i), FS de 6 em 6 h. Usa
# as classes do SlopeRandomFieldRefinement (UnsatModel, UnsatAnalysis, HPMaterial, LayerGMesh, PointLocator,
# RainTransient), compiladas aqui de la, e o material TUnsatCompleto (MaterialCompleto.h, derivado do da biblioteca)
set(SRF ${CMAKE_CURRENT_SOURCE_DIR}/../SlopeRandomFieldRefinement)
add_pz_target(NAME Rahardjo2007_formulation_tests
              SOURCES main.cpp MaterialCompleto.h ${SRF}/UnsatModel.cpp ${SRF}/UnsatModel.h ${SRF}/UnsatAnalysis.cpp
                      ${SRF}/UnsatAnalysis.h ${SRF}/HPMaterial.h ${SRF}/LayerGMesh.cpp ${SRF}/LayerGMesh.h
                      ${SRF}/PointLocator.h ${SRF}/RainTransient.cpp ${SRF}/RainTransient.h
              REQUIRED PZ_BUILD_PLASTICITY_MATERIALS
              # roda a verificacao e as 10 variantes em paralelo e faz as figuras (copiados para a pasta de build)
              FILES roda_todos.sh figuras.py)
target_include_directories(Rahardjo2007_formulation_tests PRIVATE ${SRF})
set_target_properties(Rahardjo2007_formulation_tests PROPERTIES FOLDER "UnsaturatedSoil")
