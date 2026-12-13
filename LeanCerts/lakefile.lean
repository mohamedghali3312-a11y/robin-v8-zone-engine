import Lake
open Lake DSL

package «RobinZoneCerts» where
  -- Configuration légère sans dépendances lourdes pour une vérification ultra-rapide

@[default_target]
lean_lib «ZoneChecks» where
  roots := #[`ZoneChecks]
