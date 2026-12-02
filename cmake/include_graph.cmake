# Graphe d'inclusion (#115) : choisir les tests d'une PR d'après les en-têtes qu'ils incluent
# vraiment, et non d'après leur bibliothèque et celles dont elle dépend.
#
#     wsl_include_closure(<fichier absolu> <variable>)
#
# met dans <variable> les fichiers du dépôt (chemins relatifs à la racine) que <fichier> inclut,
# transitivement, lui compris : les « #include <wsl/…> » (relais sans extension compris :
# <wsl/mdarray> → include/wsl/mdarray.hpp) et les « #include "…" » relatifs au fichier. Toutes les
# directives comptent, même sous #if : un sur-ensemble, donc jamais un test oublié. Les en-têtes
# de la bibliothèque standard sont ignorés. Résultats mémorisés par fichier (propriétés globales).
#
#     wsl_selected(<fichier absolu> <bibliothèque> <variable>)
#
# vrai si le test ou l'exemple <fichier> est à construire : tout est demandé (WSL_TESTED « ALL »),
# ou il inclut un fichier modifié (WSL_CHANGED_FILES), ou un outil de sa bibliothèque a changé
# (WSL_CHANGED_TOOLS : tools/<nom>/, dont les valeurs de référence nourrissent les tests).

function(wsl_direct_includes file variable)
    get_property(known GLOBAL PROPERTY WSL_DIRECT_${file} SET)
    if(known)
        get_property(direct GLOBAL PROPERTY WSL_DIRECT_${file})
        set(${variable} "${direct}" PARENT_SCOPE)
        return()
    endif()
    set(direct "")
    get_filename_component(directory ${file} DIRECTORY)
    file(STRINGS ${file} lines ENCODING UTF-8 REGEX "^[ \t]*#[ \t]*include[ \t]*[<\"]")
    foreach(line IN LISTS lines)
        if(line MATCHES "^[ \t]*#[ \t]*include[ \t]*<(wsl/[A-Za-z0-9_/.]+)>")
            set(target ${PROJECT_SOURCE_DIR}/include/${CMAKE_MATCH_1})
            if(NOT target MATCHES "\\.hpp$" AND EXISTS ${target}.hpp)
                set(target ${target}.hpp)
            endif()
        elseif(line MATCHES "^[ \t]*#[ \t]*include[ \t]*\"([^\"]+)\"")
            set(target ${directory}/${CMAKE_MATCH_1})
        else()
            continue()
        endif()
        if(EXISTS ${target} AND NOT IS_DIRECTORY ${target})
            get_filename_component(target ${target} ABSOLUTE)
            list(APPEND direct ${target})
        endif()
    endforeach()
    list(REMOVE_DUPLICATES direct)
    set_property(GLOBAL PROPERTY WSL_DIRECT_${file} "${direct}")
    set(${variable} "${direct}" PARENT_SCOPE)
endfunction()

function(wsl_include_closure file variable)
    get_filename_component(file ${file} ABSOLUTE)
    set(seen ${file})
    set(pending ${file})
    while(pending)
        list(POP_FRONT pending current)
        wsl_direct_includes(${current} direct)
        foreach(next IN LISTS direct)
            if(NOT next IN_LIST seen)
                list(APPEND seen ${next})
                list(APPEND pending ${next})
            endif()
        endforeach()
    endwhile()
    set(relative "")
    foreach(path IN LISTS seen)
        file(RELATIVE_PATH path ${PROJECT_SOURCE_DIR} ${path})
        list(APPEND relative ${path})
    endforeach()
    set(${variable} "${relative}" PARENT_SCOPE)
endfunction()

function(wsl_selected file library variable)
    if(WSL_TESTED STREQUAL "ALL")
        set(${variable} TRUE PARENT_SCOPE)
        return()
    endif()
    if(library IN_LIST WSL_CHANGED_TOOLS)
        set(${variable} TRUE PARENT_SCOPE)
        return()
    endif()
    wsl_include_closure(${file} closure)
    foreach(path IN LISTS closure)
        if(path IN_LIST WSL_CHANGED_FILES)
            set(${variable} TRUE PARENT_SCOPE)
            return()
        endif()
    endforeach()
    set(${variable} FALSE PARENT_SCOPE)
endfunction()
